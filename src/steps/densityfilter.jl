"""
Density filter step - removes isolated localizations by neighbor count
"""

"""
    DensityFilterConfig <: AbstractSMLMConfig

Density-based filtering that removes isolated localizations lacking nearby neighbors.

# Keywords
- `n_sigma`: Search radius in localization uncertainty units (default: 2.0)
- `min_neighbors`: Minimum neighbor count. `:auto` (default) takes the largest limit that removes hardly more than false
  localizations explain, which fall on random places: the step counts the neighbors at random places in the camera's
  field. When most localizations look like that, it warns and keeps everything.
"""
@kwdef struct DensityFilterConfig <: SMLMCore.AbstractSMLMConfig
    n_sigma::Float64 = 2.0
    min_neighbors::Union{Int, Symbol} = :auto  # :auto counts neighbors at random places (see _chance_limit)

    function DensityFilterConfig(n_sigma, min_neighbors)
        threshold = min_neighbors isa Real ? Int(min_neighbors) : min_neighbors
        return new(n_sigma, threshold)
    end
end

"""
    densityfilter_step(smld, cfg; outdir=nothing, step_number=0, verbose=Verbosity.STANDARD)

Filter localizations by neighbor density. Returns `(filtered_smld, DensityFilterInfo)`.

# Arguments
- `smld::BasicSMLD`: Input localizations
- `cfg::DensityFilterConfig`: Density filter parameters

# Keyword Arguments
- `outdir`: Output directory (nothing to skip file output)
- `step_number`: Step number for output directory naming
- `verbose`: Verbosity level

# Returns
`(filtered_smld, DensityFilterInfo)`
"""
function densityfilter_step(
        smld::BasicSMLD, cfg::DensityFilterConfig;
        outdir::Union{String, Nothing} = nothing,
        step_number::Int = 0,
        verbose::Int = Verbosity.STANDARD
    )
    v = verbose
    dir = step_outdir(outdir, step_number, cfg)

    v >= Verbosity.PROGRESS && @info "[$step_number] $(step_name(cfg))" n_sigma = cfg.n_sigma min_neighbors = cfg.min_neighbors

    n_before = length(smld.emitters)
    t = @elapsed (filtered, neighbor_counts, threshold, chance) = _filter_by_density(smld, cfg)
    n_after = length(filtered.emitters)
    n_rejected = n_before - n_after

    if dir !== nothing
        _save_densityfilter_outputs!(dir, cfg, v, t, neighbor_counts, threshold, n_before, n_after, chance)
    end

    v >= Verbosity.PROGRESS && @info "  → $n_rejected rejected (threshold=$threshold) ($(round(t, digits = 2))s)"
    return (filtered, DensityFilterInfo(n_before, n_after, threshold, t))
end

_step_summary(info::DensityFilterInfo) = Dict{Symbol, Any}(
    :n_before => info.n_before,
    :n_after => info.n_after,
    :n_rejected => info.n_before - info.n_after,
    :threshold => info.threshold
)

"""
    analyze(smld, cfg::DensityFilterConfig; outdir, step_number, verbose, checkpoint) -> (filtered_smld, StepInfo)

Filter localizations by neighbor density.
"""
function analyze(
        smld::BasicSMLD, cfg::DensityFilterConfig;
        outdir = nothing, step_number::Int = 0, verbose::Int = Verbosity.STANDARD,
        checkpoint::Int = Checkpoint.EXPENSIVE
    )
    t = @elapsed (filtered, df_info) = densityfilter_step(
        smld, cfg;
        outdir = outdir, step_number = step_number, verbose = verbose
    )

    if checkpoint >= Checkpoint.ALL
        dir = step_outdir(outdir, step_number, cfg)
        _save_step_smld(dir, filtered; filename = "smld_density.h5")
    end

    return (filtered, StepInfo(step_number, cfg, t, _step_summary(df_info); info = df_info))
end

function _filter_by_density(smld::BasicSMLD, cfg::DensityFilterConfig)
    emitters = smld.emitters
    n = length(emitters)

    n == 0 && return smld, Int[], 0, nothing

    _require_finite("densityfilter", emitters, (:x, :y, :σ_x, :σ_y))

    n_sigma = cfg.n_sigma
    σ = [sqrt(e.σ_x^2 + e.σ_y^2) for e in emitters]
    max_σ = maximum(σ)
    # A finite σ_x/σ_y can still overflow once squared. Every query radius and pair
    # threshold below is at most n_sigma * sqrt(2 * max_σ^2), so checking that bound
    # covers them all.
    isfinite(n_sigma * sqrt(2 * max_σ^2)) || throw(
        ArgumentError(
            "densityfilter: σ_x/σ_y too large to compute neighbour radii (largest σ = $max_σ); " *
                "check the upstream fit that produced this input."
        )
    )

    coords = zeros(2, n)
    for i in 1:n
        coords[1, i] = emitters[i].x
        coords[2, i] = emitters[i].y
    end
    tree = KDTree(coords)

    neighbor_counts = [_count_neighbors(tree, coords, σ, max_σ, n_sigma, view(coords, :, i), σ[i]) - 1 for i in 1:n]   # without itself

    chance = nothing
    threshold = if cfg.min_neighbors === :auto
        at_random = _neighbors_at_random_places(smld.camera, tree, coords, σ, max_σ, n_sigma)
        limit, false_share = _chance_limit(neighbor_counts, at_random)
        chance = (; at_random, false_share)
        limit
    else
        cfg.min_neighbors
    end

    keep = neighbor_counts .>= threshold
    filtered = emitters[keep]

    return BasicSMLD(filtered, smld.camera, smld.n_frames, smld.n_datasets, smld.metadata), neighbor_counts, threshold, chance
end

# Localizations closer to `place` than n_sigma combined uncertainties, `place` having the uncertainty `σ_place`.
function _count_neighbors(tree, coords, σ, max_σ, n_sigma, place, σ_place)
    # n_sigma * sqrt(σ_place^2 + max_σ^2) bounds the radius of every pair, so this changes nothing about which pass.
    candidates = inrange(tree, place, n_sigma * sqrt(σ_place^2 + max_σ^2))
    return count(j -> hypot(place[1] - coords[1, j], place[2] - coords[2, j]) < n_sigma * sqrt(σ_place^2 + σ[j]^2), candidates)
end

const _N_RANDOM_PLACES = 20_000

# Neighbors that a localization would have at places spread evenly over the camera's field, with the uncertainties of the
# data. The places are a fixed sequence (additive recurrence with irrational steps), so that a run can be repeated.
function _neighbors_at_random_places(camera, tree, coords, σ, max_σ, n_sigma)
    x_min, x_max = extrema(camera.pixel_edges_x)
    y_min, y_max = extrema(camera.pixel_edges_y)
    return map(1:_N_RANDOM_PLACES) do i
        place = [x_min + (x_max - x_min) * mod(i * 0.7548776662466927, 1), y_min + (y_max - y_min) * mod(i * 0.5698402909980532, 1)]
        _count_neighbors(tree, coords, σ, max_σ, n_sigma, place, σ[mod1(i * 7919, length(σ))])
    end
end

# Share of the localizations that the limit may remove beyond what false localizations explain.
const _EXTRA_LOSS = 0.01
# Above this share of localizations that look like random places, nothing tells molecules from false localizations.
const _MOST_FALSE = 0.8

"""
    _chance_limit(counts, at_random) -> (limit, false_share)

The neighbor limit of `min_neighbors = :auto`. `counts` are the neighbors of each localization, `at_random` those that a
localization at a random place would have.

A false localization falls on a random place. With P(k) the share that has fewer than k neighbors, the false share is
at most f = min P_counts(k) / P_random(k) over k. A limit k then removes f P_random(k) of the data that false localizations
explain, and P_counts(k) - f P_random(k) that they do not. The largest limit for which the second is at most
$(round(Int, 100 * _EXTRA_LOSS)) % is taken. When f is above $(round(Int, 100 * _MOST_FALSE)) %, the limit is 0: evenly spread
molecules seen once look the same as false localizations.
"""
function _chance_limit(counts::Vector{Int}, at_random::Vector{Int})
    # data[k] and random[k]: the shares with fewer than k neighbors
    top = maximum(counts) + 1
    data, random = _shares_below(counts, top), _shares_below(at_random, top)
    # Only limits below which enough random places lie to tell their share
    false_share = minimum((data[k] / random[k] for k in 1:top if random[k] > 0.05); init = 1.0)
    if false_share > _MOST_FALSE
        @warn "Most localizations have as few neighbors as random places have, so false ones cannot be told from molecules; keeping all. Set min_neighbors to filter"
        return 0, false_share
    end
    # Both shares grow with k, but their difference need not: stop at the first limit that takes too much.
    limit = 0
    for k in 1:top
        data[k] - false_share * random[k] > _EXTRA_LOSS && break
        limit = k
    end
    return limit, false_share
end

# Share of `counts` below k, for k from 1 to `top`.
function _shares_below(counts::Vector{Int}, top::Int)
    bins = zeros(Int, top)
    for c in counts
        c < top && (bins[c + 1] += 1)
    end
    return cumsum(bins) ./ length(counts)
end

function _save_densityfilter_outputs!(
        dir::String, cfg::DensityFilterConfig, v::Int, t::Float64,
        neighbor_counts::Vector{Int}, threshold::Int, n_before::Int, n_after::Int, chance
    )
    mkpath(dir)
    _save_config!(dir, cfg)
    _save_info!(dir, DensityFilterInfo(n_before, n_after, threshold, t))

    return if v >= Verbosity.STANDARD
        _write_densityfilter_stats(dir, cfg, n_before, n_after, threshold, t, chance)
        _save_densityfilter_figures(dir, neighbor_counts, threshold, cfg, chance)
    end
end

function _write_densityfilter_stats(dir, cfg, n_before, n_after, threshold, t, chance)
    n_rejected = n_before - n_after
    pct_rejected = n_before == 0 ? 0.0 : round(100 * n_rejected / n_before, digits = 1)

    filepath = joinpath(dir, "stats.md")
    return open(filepath, "w") do io
        println(io, "# Density Filter Statistics\n")
        println(io, "## Summary")
        println(io, "- **Input**: $n_before")
        println(io, "- **Output**: $n_after")
        println(io, "- **Rejected**: $n_rejected ($pct_rejected%)")
        println(io, "- **Threshold**: $threshold neighbors")
        chance === nothing || println(
            io, "- **False localizations**: at most $(round(100 * chance.false_share, digits = 1))% of the input, those that have as few neighbors as random places in the field"
        )
        println(io, "- **Time**: $(round(t, digits = 2))s")
        println(io, "")
        println(io, "## Parameters")
        println(io, "- n_sigma: $(cfg.n_sigma)")
        println(io, "- min_neighbors: $(cfg.min_neighbors)")
    end
end

function _save_densityfilter_figures(dir, neighbor_counts, threshold, cfg, chance)
    isempty(neighbor_counts) && return

    # Build histogram for visualization - use actual max, no artificial cap
    max_neighbor = maximum(neighbor_counts)
    hist_bins = zeros(Int, max_neighbor + 1)
    for c in neighbor_counts
        hist_bins[c + 1] += 1
    end

    method_str = cfg.min_neighbors === :auto ? "automatic" : "manual"

    fig = Figure(size = (800, 500))
    ax = Axis(
        fig[1, 1],
        xlabel = "Number of Neighbors (within $(cfg.n_sigma)σ)",
        ylabel = "Count",
        title = "Neighbor Count Distribution (threshold = $threshold ($method_str))"
    )

    # Draw histogram bars
    barplot!(ax, 0:max_neighbor, hist_bins, color = :steelblue)

    # What false localizations at random places would give
    if chance !== nothing
        expected = diff([0.0; _shares_below(chance.at_random, max_neighbor + 1)]) .* chance.false_share .* length(neighbor_counts)
        stairs!(ax, 0:max_neighbor, expected, color = :orange, linewidth = 2, step = :center, label = "False ones, at most")
    end

    # Draw threshold
    vlines!(ax, [threshold - 0.5], color = :red, linestyle = :dash, linewidth = 2, label = "Threshold ($threshold)")

    # Add legend with stats
    n_rejected = sum(hist_bins[1:min(threshold, length(hist_bins))])
    n_kept = sum(hist_bins) - n_rejected
    pct_rejected = round(100 * n_rejected / sum(hist_bins), digits = 1)

    Legend(
        fig[1, 2], ax, "Method",
        framevisible = true,
        padding = (10, 10, 10, 10)
    )

    # Add stats text
    text!(
        ax, 0.95, 0.95,
        text = "Threshold: $threshold neighbors\nRejected: $n_rejected ($pct_rejected%)\nKept: $n_kept",
        align = (:right, :top),
        space = :relative,
        fontsize = 12
    )

    return save(joinpath(dir, "neighbor_histogram.png"), fig)
end
