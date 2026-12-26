"""
Cross-correlation g(r) step — pair cross-correlation between two channels.

Dispatches on `CrossCorrConfig <: AbstractMultiTargetStep` operating on
`Vector{BasicSMLD}`. Pass-through: SMLDs are not modified.

Computes the pair cross-correlation function g(r) in coordinate space using
KDTree range queries with Ripley's isotropic edge correction.
- g(r) > 1: spatial clustering / co-localization
- g(r) = 1: random (CSR)
- g(r) < 1: exclusion / anti-correlation

Each channel's density normalizes against its OWN camera's whole pixel-edge FOV area
(`(x_max-x_min)*(y_max-y_min)`), not the localizations' actual spatial extent. When the
sample occupies only part of the FOV (e.g. a small cell in a large field), the true local
density is higher than this FOV-wide estimate, so even CSR data confined to that
sub-region will read g(r) > 1 rather than tending to 1.
"""

"""
    CrossCorrConfig <: AbstractMultiTargetStep

Configuration for pair cross-correlation g(r) between two channels.

# Fields
- `r_max`: Maximum correlation distance in μm (default: 1.0)
- `dr`: Radial bin width in μm (default: 0.01)
- `edge_correction`: Apply Ripley's isotropic edge correction (default: true)
- `channels`: Which channels to correlate, as 1-based indices (default: (1, 2))
"""
@kwdef struct CrossCorrConfig <: AbstractMultiTargetStep
    r_max::Float64 = 1.0
    dr::Float64 = 0.01
    edge_correction::Bool = true
    channels::Tuple{Int, Int} = (1, 2)
end

"""
    crosscorr_step(smlds, cfg; outdir, step_number, verbose, labels) -> (smlds, CrossCorrInfo)

Compute pair cross-correlation g(r) between two channels. SMLDs pass through unmodified.
"""
function crosscorr_step(
        smlds::Vector{<:SMLMCore.BasicSMLD}, cfg::CrossCorrConfig;
        outdir::Union{String, Nothing} = nothing,
        step_number::Int = 0,
        verbose::Int = Verbosity.STANDARD,
        labels::Vector{Symbol} = Symbol[]
    )
    v = verbose
    dir = step_outdir(outdir, step_number, cfg)

    ch_a, ch_b = cfg.channels
    (1 <= ch_a <= length(smlds) && 1 <= ch_b <= length(smlds)) ||
        throw(ArgumentError("CrossCorrConfig channels ($ch_a, $ch_b) out of range for $(length(smlds)) channels"))
    ch_a != ch_b || throw(ArgumentError("CrossCorrConfig channels must be different (got $ch_a, $ch_b)"))

    label_a = length(labels) >= ch_a ? labels[ch_a] : Symbol("Ch$ch_a")
    label_b = length(labels) >= ch_b ? labels[ch_b] : Symbol("Ch$ch_b")

    v >= Verbosity.PROGRESS && @info "[$step_number] crosscorr: $label_a × $label_b, r_max=$(cfg.r_max)μm, dr=$(cfg.dr)μm"

    smld_a = smlds[ch_a]
    smld_b = smlds[ch_b]

    t = @elapsed (r, g, area, n_a, n_b) = _compute_crosscorr(smld_a, smld_b, cfg)
    left_out = (length(smld_a.emitters) - n_a, length(smld_b.emitters) - n_b)
    for (label, n) in ((label_a, n_a), (label_b, n_b))
        n == 0 && @warn "crosscorr: no localizations to correlate in channel $label; g(r) = 1 is a placeholder, not a result"
    end

    if dir !== nothing
        mkpath(dir)
        _save_config!(dir, cfg)

        cc_info = CrossCorrInfo(r, g, n_a, n_b, area, cfg.r_max, cfg.dr, label_a, label_b, t)
        _save_info!(dir, cc_info)

        _write_crosscorr_csv(dir, r, g)

        if v >= Verbosity.STANDARD
            _write_crosscorr_stats(dir, cfg, cc_info, left_out)
            _save_crosscorr_plot(dir, r, g, label_a, label_b)
        end
    end

    v >= Verbosity.PROGRESS && any(>(0), left_out) &&
        @info "  localizations outside the camera field left out: $(left_out[1]) in $label_a, $(left_out[2]) in $label_b"
    v >= Verbosity.PROGRESS && @info "  -> g(r) computed: $(length(r)) bins, peak=$(round(maximum(g; init = 0.0), digits = 2)) ($(round(t, digits = 2))s)"

    info = CrossCorrInfo(r, g, n_a, n_b, area, cfg.r_max, cfg.dr, label_a, label_b, t)
    return (smlds, info)
end

_step_summary(info::CrossCorrInfo) = Dict{Symbol, Any}(
    :n_a => info.n_a,
    :n_b => info.n_b,
    :n_bins => length(info.r),
    :peak_g => isempty(info.g) ? 0.0 : round(first(_crosscorr_peak(info.r, info.g)), digits = 3),
    :channel_a => info.channel_a,
    :channel_b => info.channel_b,
)

"""
    analyze(smlds::Vector{BasicSMLD}, cfg::CrossCorrConfig; outdir, step_number, verbose, labels, colors) -> (smlds, StepInfo)

Multi-target dispatch: pair cross-correlation. SMLDs pass through. Accepts
both `labels` and `colors` (every multi-target step does), but only reads
`labels`.
"""
function analyze(
        smlds::Vector{<:SMLMCore.BasicSMLD}, cfg::CrossCorrConfig;
        outdir = nothing, step_number::Int = 0, verbose::Int = Verbosity.STANDARD,
        labels::Vector{Symbol} = Symbol[], colors::Vector{Symbol} = Symbol[]
    )
    t = @elapsed (smlds, cc_info) = crosscorr_step(
        smlds, cfg;
        outdir = outdir, step_number = step_number, verbose = verbose, labels = labels
    )
    return (smlds, StepInfo(step_number, cfg, t, _step_summary(cc_info); info = cc_info))
end

# ============================================================
# Core algorithm
# ============================================================

"""
    _compute_crosscorr(smld_a, smld_b, cfg) -> (r, g, area, n_a, n_b)

Compute pair cross-correlation g(r) between two SMLDs using KDTree + Ripley's edge correction.
`n_a` and `n_b` are the localizations used.
"""
function _compute_crosscorr(smld_a::SMLMCore.BasicSMLD, smld_b::SMLMCore.BasicSMLD, cfg::CrossCorrConfig)
    # The edge correction holds only inside the camera's field, and drift correction or
    # alignment can move some localizations outside it.
    em_a, em_b = cfg.edge_correction ? (_in_field(smld_a), _in_field(smld_b)) : (smld_a.emitters, smld_b.emitters)
    n_a = length(em_a)
    n_b = length(em_b)

    # FOV bounds from camera (use channel A's camera; should be the same)
    cam = smld_a.camera
    x_min = first(cam.pixel_edges_x)
    x_max = last(cam.pixel_edges_x)
    y_min = first(cam.pixel_edges_y)
    y_max = last(cam.pixel_edges_y)
    area = (x_max - x_min) * (y_max - y_min)
    bounds = (x_min, x_max, y_min, y_max)

    # Bin edges — use dr as the step so the pair-counting width (floor(dist/dr)),
    # the annulus areas, and the r_centers all share one width. When r_max is not
    # an integer multiple of dr the last edge (n_bins*dr) extends just past r_max.
    ratio = cfg.r_max / cfg.dr
    n_bins = ratio ≈ round(ratio) ? round(Int, ratio) : ceil(Int, ratio)     # 0.07 / 0.01 is a little above 7
    r_edges = range(0.0, step = cfg.dr, length = n_bins + 1)
    r_centers = [(r_edges[i] + r_edges[i + 1]) / 2 for i in 1:n_bins]
    search_radius = last(r_edges)   # = n_bins*dr, the outer edge of the last bin

    # Handle empty channels
    if n_a == 0 || n_b == 0
        return (collect(r_centers), ones(n_bins), area, n_a, n_b)
    end

    # Channel B density uses channel B's OWN FOV (its camera may differ from A's).
    cam_b = smld_b.camera
    xb_min = first(cam_b.pixel_edges_x)
    xb_max = last(cam_b.pixel_edges_x)
    yb_min = first(cam_b.pixel_edges_y)
    yb_max = last(cam_b.pixel_edges_y)
    area_b = (xb_max - xb_min) * (yb_max - yb_min)

    # Ripley edge weights are computed against channel A's bounds (the A points are the
    # query centers). This correction assumes A and B share a FOV; full different-FOV
    # support (correlating over the A∩B intersection region) is a future enhancement.
    if !(
            isapprox(x_min, xb_min; atol = 1.0e-6) && isapprox(x_max, xb_max; atol = 1.0e-6) &&
                isapprox(y_min, yb_min; atol = 1.0e-6) && isapprox(y_max, yb_max; atol = 1.0e-6)
        )
        @warn "CrossCorr: channels A and B have different FOVs; edge correction assumes a shared FOV (intersection-region support is a future enhancement)." bounds_a = bounds bounds_b = (xb_min, xb_max, yb_min, yb_max)
    end

    # Build KDTree from channel B
    coords_b = zeros(2, n_b)
    for i in 1:n_b
        coords_b[1, i] = em_b[i].x
        coords_b[2, i] = em_b[i].y
    end
    tree_b = KDTree(coords_b)

    # Accumulate weighted pair counts per bin
    counts = zeros(Float64, n_bins)
    density_b = n_b / area_b

    # A localization with less than 1 % of a circle inside the field, the least weight there is, does not count at that distance: no
    # weight makes up for what it cannot see. Up to half the field's shorter side a quarter of every circle is inside.
    far = cfg.edge_correction ? ((searchsortedlast(r_centers, min(x_max - x_min, y_max - y_min) / 2) + 1):n_bins) : (1:0)
    counted = trues(n_bins)
    n_counted = fill(n_a, n_bins)

    point = zeros(2)   # reused query buffer — avoids a per-emitter [xa, ya] allocation
    for i in 1:n_a
        xa, ya = em_a[i].x, em_a[i].y
        point[1] = xa; point[2] = ya
        for k in far
            counted[k] = _ripley_edge_weight(xa, ya, r_centers[k], bounds) > 0.01
            n_counted[k] -= !counted[k]
        end
        idxs = inrange(tree_b, point, search_radius)

        for j in idxs
            xb, yb = em_b[j].x, em_b[j].y
            dist = sqrt((xa - xb)^2 + (ya - yb)^2)
            # Keep dist == 0: for a cross-correlation of two DISTINCT channels an
            # exactly-coincident A/B pair is the strongest co-localization signal
            # (not a self-pair). It lands in bin 1.

            bin = floor(Int, dist / cfg.dr) + 1
            (bin > n_bins || !counted[bin]) && continue

            if cfg.edge_correction
                w = _ripley_edge_weight(xa, ya, dist, bounds)
                counts[bin] += 1.0 / w
            else
                counts[bin] += 1.0
            end
        end
    end

    # Normalize: g(r) = counts(r) / (n_A * density_B * annulus_area). NaN where the field holds no pair that far apart.
    g = zeros(Float64, n_bins)
    for k in 1:n_bins
        annulus_area = pi * (r_edges[k + 1]^2 - r_edges[k]^2)
        g[k] = n_counted[k] > 0 ? counts[k] / (n_counted[k] * density_b * annulus_area) : NaN
    end

    return (collect(r_centers), g, area, n_a, n_b)
end

# The highest g(r) and its distance, without the distances at which nothing could be measured.
_crosscorr_peak(r, g) = findmax(x -> isnan(x) ? -Inf : x, g) |> ((peak, k),) -> (peak, r[k])

# The localizations inside the camera's field, edges included.
function _in_field(smld::SMLMCore.BasicSMLD)
    x_min, x_max = extrema(smld.camera.pixel_edges_x)
    y_min, y_max = extrema(smld.camera.pixel_edges_y)
    return filter(e -> x_min <= e.x <= x_max && y_min <= e.y <= y_max, smld.emitters)
end

"""
    _ripley_edge_weight(x, y, r, bounds) -> Float64

Ripley's isotropic edge correction: fraction of circle circumference at (x,y)
with radius r that falls inside the rectangular FOV defined by bounds. (x,y) lies inside it.

Returns a weight in (0, 1]. Points near boundaries get lower weights,
which are inverted to up-weight their contributions.
"""
function _ripley_edge_weight(x::Real, y::Real, r::Real, bounds::NTuple{4, <:Real})
    x_min, x_max, y_min, y_max = bounds

    # r == 0: a zero-radius circle is a point fully inside the FOV → weight 1.0.
    # Makes the coincident-pair (dist==0) contribution unambiguous and avoids any
    # 0/0 in the arc math below.
    r == 0 && return 1.0

    # Distances to each boundary
    d_left = x - x_min
    d_right = x_max - x
    d_bottom = y - y_min
    d_top = y_max - y

    # If circle fits entirely inside FOV, weight = 1
    if d_left >= r && d_right >= r && d_bottom >= r && d_top >= r
        return 1.0
    end

    # Compute the angle subtended by the arc outside each boundary
    # For a boundary at distance d < r, the arc outside subtends 2*acos(d/r)
    theta_outside = 0.0

    for d in (d_left, d_right, d_bottom, d_top)
        if d < r
            theta_outside += 2.0 * acos(clamp(d / r, -1.0, 1.0))
        end
    end

    # Corner corrections: if circle extends past two adjacent boundaries,
    # the corner region is double-counted. Check each of the 4 corners.
    # A corner at (cx, cy) contributes if both dx and dy < r AND
    # the corner is within the circle (sqrt(dx^2 + dy^2) < r)
    corners = (
        (d_left, d_bottom), (d_left, d_top),
        (d_right, d_bottom), (d_right, d_top),
    )

    for (dx, dy) in corners
        if dx < r && dy < r && dx^2 + dy^2 < r^2
            # The corner overlap angle needs to be added back
            # (it was subtracted twice, once for each boundary)
            theta_outside -= acos(clamp(dx / r, -1.0, 1.0)) + acos(clamp(dy / r, -1.0, 1.0)) - pi / 2
        end
    end

    theta_inside = 2pi - clamp(theta_outside, 0.0, 2pi)
    weight = theta_inside / (2pi)
    return max(weight, 0.01)  # Floor to avoid division by near-zero
end

# ============================================================
# Output helpers
# ============================================================

function _write_crosscorr_csv(dir::String, r::Vector{Float64}, g::Vector{Float64})
    filepath = joinpath(dir, "crosscorr_gr.csv")
    return open(filepath, "w") do io
        println(io, "r,g")
        for i in eachindex(r)
            println(io, "$(r[i]),$(g[i])")
        end
    end
end

function _write_crosscorr_stats(dir::String, cfg::CrossCorrConfig, info::CrossCorrInfo, left_out::NTuple{2, Int})
    filepath = joinpath(dir, "stats.md")
    peak_g, peak_r = isempty(info.g) ? (0.0, 0.0) : _crosscorr_peak(info.r, info.g)

    return open(filepath, "w") do io
        println(io, "# Cross-Correlation g(r) Statistics\n")
        println(io, "## Summary")
        println(io, "- **Channel A**: $(info.channel_a) ($(info.n_a) localizations used, $(left_out[1]) outside the camera field left out)")
        println(io, "- **Channel B**: $(info.channel_b) ($(info.n_b) localizations used, $(left_out[2]) outside the camera field left out)")
        println(io, "- **FOV area**: $(round(info.area, digits = 2)) μm²")
        println(io, "- **r_max**: $(cfg.r_max) μm")
        println(io, "- **dr**: $(cfg.dr) μm")
        println(io, "- **Edge correction**: $(cfg.edge_correction ? "Ripley's isotropic" : "none")")
        println(io, "- **Peak g(r)**: $(round(peak_g, digits = 3)) at r = $(round(peak_r, digits = 4)) μm")
        println(io, "- **Time**: $(round(info.elapsed_s, digits = 2))s")
    end
end

function _save_crosscorr_plot(
        dir::String, r::Vector{Float64}, g::Vector{Float64},
        label_a::Symbol, label_b::Symbol
    )
    isempty(r) && return

    peak_g, peak_r = _crosscorr_peak(r, g)

    fig = Figure(size = (700, 450))
    ax = Axis(
        fig[1, 1],
        xlabel = "r (μm)",
        ylabel = "g(r)",
        title = "Cross-correlation: $label_a × $label_b",
    )

    lines!(ax, r, g, color = :steelblue, linewidth = 2)
    hlines!(ax, [1.0], color = :gray40, linestyle = :dash, linewidth = 1, label = "CSR (g=1)")

    # Annotate peak if above CSR
    if peak_g > 1.05
        scatter!(ax, [peak_r], [peak_g], color = :red, markersize = 8)
        text!(
            ax, peak_r, peak_g,
            text = "  g=$(round(peak_g, digits = 2))",
            fontsize = 11, color = :red, align = (:left, :bottom)
        )
    end

    axislegend(ax, position = :rt, framevisible = false)
    return save(joinpath(dir, "crosscorr_gr.png"), fig)
end
