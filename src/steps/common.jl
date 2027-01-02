"""
Common helper functions shared across analysis steps.
"""

# Fallback summary dispatch - overridden per step
_step_summary(::SMLMCore.AbstractSMLMInfo) = Dict{Symbol, Any}()

"""
    _require_finite(step::AbstractString, emitters, fields::Tuple)

Throw `ArgumentError` naming the first field (in `fields` order) that has any
non-finite value across `emitters`, and how many localizations are affected.
Shared by the filter steps' NaN guards, so a non-finite value in any field
they read (not just the one field each step originally checked) fails with a
clear message instead of an obscure error further downstream (e.g.
`InexactError` in `_bin_index` from a NaN `x`/`y`).
"""
function _require_finite(step::AbstractString, emitters, fields::Tuple)
    for field in fields
        n_nonfinite = count(e -> !isfinite(getfield(e, field)), emitters)
        n_nonfinite > 0 && throw(
            ArgumentError(
                "$step: $n_nonfinite localization(s) have a non-finite $field; " *
                    "check the upstream fit that produced this input."
            )
        )
    end
    return nothing
end

"""
    _calculate_mode(values; n_bins=100)

Calculate the mode of a distribution using histogram binning.
Returns the center of the most populated bin.

Uses a median-centered range (median ± 3×MAD) to avoid outlier peaks
at large fitted PSF sigma pulling the mode away from the true peak.
"""
function _calculate_mode(values::Vector{T}; n_bins = 100) where {T <: Real}
    isempty(values) && return zero(T)

    valid = filter(x -> isfinite(x) && x > 0, values)
    isempty(valid) && return zero(T)

    med = median(valid)
    mad_val = median(abs.(valid .- med))
    mad_val == 0 && return med

    # Median-centered range: captures the primary peak, excludes outlier clusters
    lo = max(med - 3 * mad_val, minimum(valid))
    hi = med + 3 * mad_val
    lo >= hi && return med

    edges = range(lo, hi, length = n_bins + 1)
    counts = zeros(Int, n_bins)

    for v in valid
        if lo <= v <= hi
            bin_idx = clamp(floor(Int, (v - lo) / (hi - lo) * n_bins) + 1, 1, n_bins)
            counts[bin_idx] += 1
        end
    end

    mode_idx = argmax(counts)
    return T((edges[mode_idx] + edges[mode_idx + 1]) / 2)
end

"""
    _grid_figure_size(data; n_cols=4, n_rows=3, panel_height=200)

Calculate figure size for grid overlay plots based on data aspect ratio.
"""
function _grid_figure_size(data; n_cols = 4, n_rows = 3, panel_height = 200)
    data_height, data_width = size(data, 1), size(data, 2)
    data_aspect = data_width / data_height
    panel_width = round(Int, panel_height * data_aspect)
    fig_width = panel_width * n_cols + 100
    fig_height = panel_height * n_rows + 150
    return (fig_width, fig_height)
end

"""
    _plot_colorrange(lo, hi) -> (lo, hi)

Color range for a data-derived `colorrange`. Returns `(lo, hi)` unchanged when both ends are
finite and distinct as Float32 (Makie stores a colorrange as `Vec2f`). Otherwise (equal ends, or
NaN/Inf from degenerate data) it returns a range centered on the end `c` that is finite as Float32,
with half-width `1e-3 * max(|c|, 1)` clipped to the Float32 range, or `(0.0, 1.0)` when neither end
is finite as Float32. Makie before 0.24.14 throws on a user-set `cmin == cmax`, which would abort a
diagnostic save over a flat frame or constant photons.
"""
_plot_colorrange(lo, hi) = _finite_plot_range(lo, hi, 1.0e-3)

"""
    _plot_limits(lo, hi) -> (lo, hi)

Axis limits for `xlims!`/`ylims!` from data or filter bounds. Same rule as
`_plot_colorrange`, with a wider fallback half-width (`0.1 * max(|c|, 1)`) so a single
value sits in a readable window. Makie throws on equal or non-finite axis limits ("Can't set x
limits to the same value"), which one localization, a constant column or an open `(0, Inf)`
filter bound would otherwise produce. Reversed finite ends are put in order first.
"""
_plot_limits(lo, hi) = lo > hi ? _finite_plot_range(hi, lo, 0.1) : _finite_plot_range(lo, hi, 0.1)

function _finite_plot_range(lo, hi, rel)
    l, h = Float32(lo), Float32(hi)
    isfinite(l) && isfinite(h) && h > l && return (lo, hi)
    c = isfinite(l) ? Float64(lo) : (isfinite(h) ? Float64(hi) : NaN)
    isfinite(c) || return (0.0, 1.0)
    w = max(abs(c), 1.0) * rel
    # Clip to the Float32 range: near floatmax(Float32) the widened ends would round to Inf32.
    m = Float64(floatmax(Float32))
    return (max(c - w, -m), min(c + w, m))
end

"""
    _save_box_overlay(dir, filename, images, x_corners, y_corners, frame_indices, box_size, box_colors; ...)

Core box-overlay renderer: a grid of sample frames (contrast-stretched grayscale) with a
colored `box_size` rectangle drawn at each `(x_corner, y_corner)` on its frame. This is the
shared "boxes on the raw data" diagnostic style — detectfit (`detection_overlay.png`) and filter
(`fit_overlay.png`) render through it so the whole pipeline's overlays are one visual family.

The box-geometry is passed as plain arrays so non-ROIBatch callers use the identical
renderer; see the `roi_batch` convenience method below.
"""
function _save_box_overlay(
        dir, filename, images, x_corners, y_corners, frame_indices, box_size,
        box_colors; kwargs...
    )
    r = _box_overlay_figure(images, x_corners, y_corners, frame_indices, box_size, box_colors; kwargs...)
    return save(joinpath(dir, filename), r.fig)
end

"""
    _wrap_title(s, max_chars) -> String

Break a one-line legend into lines of at most `max_chars` characters, at its spaces: whole
criteria (separated by two spaces) where they fit, and a criterion longer than a line broken
between its words.
"""
function _wrap_title(s::AbstractString, max_chars::Integer)
    lines = String[]
    cur = ""
    for part in split(s, "  "; keepempty = false)
        words = length(part) <= max_chars ? [part] : split(part, ' '; keepempty = false)
        for (k, w) in enumerate(words)
            sep = k == 1 ? "  " : " "
            if isempty(cur)
                cur = String(w)
            elseif length(cur) + length(sep) + length(w) <= max_chars
                cur = cur * sep * w
            else
                push!(lines, cur)
                cur = String(w)
            end
        end
    end
    isempty(cur) || push!(lines, cur)
    return join(lines, "\n")
end

"""
    _box_overlay_figure(images, x_corners, y_corners, frame_indices, box_size, box_colors; ...) -> (; fig, label)

Build the box-overlay figure (see `_save_box_overlay`). A `suptitle` is wrapped to the figure's
width, and the figure is widened when a line is still wider than it, so the legend is never cut
off; `label` is its Label block (or `nothing`).
"""
function _box_overlay_figure(
        images, x_corners, y_corners, frame_indices, box_size, box_colors;
        title_prefix = "Frame", frame_labels = nothing, suptitle = nothing
    )
    n_frames = size(images, 3)
    sample = [round(Int, x) for x in range(1, n_frames, length = min(12, n_frames))]
    display_labels = frame_labels !== nothing ? frame_labels : sample

    # Contrast stretch: dark background, spot cores retain structure
    sample_frames = sample[1:min(4, length(sample))]
    # Finite pixels only: quantile throws on NaN; an all-NaN sample falls back in _plot_colorrange.
    sample_data = filter(isfinite, vec(images[:, :, sample_frames]))
    pmin = isempty(sample_data) ? NaN : Float64(quantile(sample_data, 0.25))    # Below background -> solid black
    pmax = isempty(sample_data) ? NaN : Float64(quantile(sample_data, 0.9995))  # Above most spot peaks -> preserve core detail

    fig_size = _grid_figure_size(images)
    fig = Figure(size = fig_size)
    label = nothing
    if suptitle !== nothing
        # At 11 pt a character is about 5 px wide; 6.6 px per character leaves a margin.
        max_chars = max(20, floor(Int, (fig_size[1] - 40) / (0.6 * 11)))
        # _wrap_title does the wrapping, so Makie's own word wrap (which a theme can turn on)
        # stays off and the Label keeps a measurable width.
        label = Label(fig[0, 1:4], _wrap_title(suptitle, max_chars), fontsize = 11, word_wrap = false)
        # A frame so narrow that a wrapped line (or one long word) is still wider than the
        # figure widens the figure to the measured legend.
        w = label.layoutobservables.autosize[][1]
        need = w === nothing ? 0 : ceil(Int, w) + 40
        need > fig_size[1] && resize!(fig.scene, need, fig_size[2])
    end

    for (idx, frame_num) in enumerate(sample)
        row = div(idx - 1, 4) + 1
        col = mod(idx - 1, 4) + 1

        ax = Axis(fig[row, col], title = "$title_prefix $(display_labels[idx])", aspect = DataAspect(), yreversed = true)
        heatmap!(ax, images[:, :, frame_num]', colormap = :grays, colorrange = _plot_colorrange(pmin, pmax))

        frame_mask = frame_indices .== frame_num
        # One line for all boxes of a color, broken by NaN: a plot for each box takes minutes with thousands of them.
        for c in unique(box_colors[frame_mask])
            corners = zip(x_corners[frame_mask .& (box_colors .== c)], y_corners[frame_mask .& (box_colors .== c)])
            outline = [Point2f(x + dx, y + dy) for (x, y) in corners for (dx, dy) in ((0, 0), (box_size, 0), (box_size, box_size), (0, box_size), (0, 0), (NaN, NaN))]
            lines!(ax, outline, color = c, linewidth = 0.5)
        end
        hidedecorations!(ax)
    end

    return (; fig, label)
end

"""
    _save_box_overlay(dir, filename, images, roi_batch, box_colors; ...)

ROIBatch convenience (detectfit/filter): unpack `x_corners`/`y_corners`/`frame_indices`/`roi_size`
and delegate to the core renderer above. Behavior unchanged for existing callers.
"""
function _save_box_overlay(dir, filename, images, roi_batch, box_colors; kwargs...)
    return _save_box_overlay(
        dir, filename, images, roi_batch.x_corners, roi_batch.y_corners,
        roi_batch.frame_indices, roi_batch.roi_size, box_colors; kwargs...
    )
end

"""
    _estimate_bleaching_rate(frame_counts, frames = eachindex(frame_counts)) -> NamedTuple or nothing

Fit `N(t) = a + b*exp(-k*t)` to a per-frame localization count vector by maximum likelihood
for Poisson counts (Nelder-Mead), from a linearized guess on the smoothed counts. The fit takes
the counts as they are: a fit to the smoothed ones makes a fast decay come out too slow. Their
smoothed version is for the figure, and `r_squared` compares it with the model smoothed the same way.

This is the OBSERVED decay rate, not the true k_bleach for GenericFluor:
bleaching only occurs from the On state, so `k_observed = k_bleach * P_on`,
where `P_on = k_on/(k_on+k_off)` is the duty cycle. To get true k_bleach:
`k_bleach = k_observed / P_on`.

`frames` are the frames that were recorded; one without a localization is a count of zero.

Returns `(k_bleach, N_0, offset, half_life, r_squared, valid_frames, smoothed)`
or `nothing` if the fit fails, its half-life is under one frame, or a constant describes the counts about as well.
"""
function _estimate_bleaching_rate(frame_counts::Vector{Int}, frames = eachindex(frame_counts))
    count(>(0), frame_counts) < 10 && return nothing
    valid_frames = collect(frames)
    valid_counts = frame_counts[valid_frames]

    window = min(50, length(valid_counts) ÷ 10)
    smooth(v) = window > 1 ? [mean(view(v, max(1, i - window):min(length(v), i + window))) for i in eachindex(v)] : Float64.(v)
    smoothed = smooth(valid_counts)

    # Initial guess from linearized fit
    tail_start = max(1, round(Int, 0.9 * length(smoothed)))
    a0 = mean(smoothed[tail_start:end])

    shifted = smoothed .- a0
    pos_mask = shifted .> 0
    sum(pos_mask) < 10 && return nothing

    x_lin = Float64.(valid_frames[pos_mask])
    y_lin = log.(shifted[pos_mask])

    n = length(x_lin)
    sum_x = sum(x_lin)
    sum_y = sum(y_lin)
    sum_xy = sum(x_lin .* y_lin)
    sum_x2 = sum(x_lin .^ 2)
    denom = n * sum_x2 - sum_x^2
    abs(denom) < 1.0e-10 && return nothing

    slope = (n * sum_xy - sum_x * sum_y) / denom
    intercept = (sum_y - slope * sum_x) / n
    k0 = -slope
    b0 = exp(intercept)
    k0 <= 0 && return nothing

    # Nelder-Mead refinement with physical non-negativity constraints on (a, b, k).
    # The model a + b*exp(-k*t) has a flat-data degeneracy where (a ≪ 0, b ≫ 0, k ≈ 0)
    # fits the mean equally well as any physical solution — R² stays high while the fit
    # is meaningless. Inf penalties on negative a or b block that basin.
    t = Float64.(valid_frames)
    function cost(p)      # the negative log-likelihood, without its constant term
        a, b, k = p
        (k <= 0 || a < 0 || b < 0) && return Inf
        return sum(zip(t, valid_counts)) do (tᵢ, nᵢ)
            λ = a + b * exp(-k * tᵢ)
            nᵢ == 0 ? λ : λ > 0 ? λ - nᵢ * log(λ) : Inf
        end
    end

    result = Optim.optimize(
        cost, [a0, b0, k0], Optim.NelderMead(),
        Optim.Options(iterations = 5000, g_tol = 1.0e-8)
    )

    a_fit, b_fit, k_fit = Optim.minimizer(result)
    (k_fit <= 0 || a_fit < 0 || b_fit < 0) && return nothing

    half_life = log(2) / k_fit

    # Nothing to report: one bright frame, which does not fix both the amplitude and the rate, or no decay within the movie.
    1 <= half_life <= 5 * length(valid_counts) || return nothing

    # The decay has to describe the counts better than a constant does: a gain in log-likelihood of 10, which Poisson counts
    # without a decay reach in fewer than 1 movie in 1000. Counts of blinking molecules scatter more than Poisson counts, so
    # the gain is divided by how much more: the χ² per degree of freedom of the counts in 20 blocks of frames.
    expected = a_fit .+ b_fit .* exp.(-k_fit .* t)
    step = cld(length(t), 20)
    blocks = [i:min(i + step - 1, length(t)) for i in 1:step:length(t)]
    chi2(r) = (E = sum(view(expected, r)); E > 0 ? (sum(view(valid_counts, r)) - E)^2 / E : 0.0)
    scatter = max(1.0, sum(chi2, blocks) / max(1, length(blocks) - 3))
    constant = sum(valid_counts) * (1 - log(mean(valid_counts)))
    constant - Optim.minimum(result) > 10 * scatter || return nothing

    y_pred = smooth(expected)
    ss_res = sum((smoothed .- y_pred) .^ 2)
    ss_tot = sum((smoothed .- mean(smoothed)) .^ 2)
    r_squared = ss_tot > 0 ? 1 - ss_res / ss_tot : 0.0

    return (
        k_bleach = k_fit, N_0 = b_fit, offset = a_fit, half_life = half_life, r_squared = r_squared,
        valid_frames = valid_frames, smoothed = smoothed,
    )
end

"""
    _loc_per_frame(smld) -> (counts, frames)

Localizations in each absolute frame, `(dataset - 1) * n_frames + frame`, and the absolute
frames that were recorded: all of them, except past the end of a dataset that DetectFit
found shorter (`metadata["frames_per_dataset"]`).
"""
function _loc_per_frame(smld::BasicSMLD)
    n = smld.n_frames
    counts = zeros(Int, n * smld.n_datasets)
    for e in smld.emitters
        abs_frame = (e.dataset - 1) * n + e.frame
        checkbounds(Bool, counts, abs_frame) && (counts[abs_frame] += 1)
    end
    lengths = get(smld.metadata, "frames_per_dataset", Int[])
    frames = [(d - 1) * n + f for d in 1:smld.n_datasets for f in 1:n if d > length(lengths) || f <= lengths[d]]
    return counts, frames
end

"""
    _save_loc_per_frame(dir, smld; filename, title) -> bleach_result or nothing

Plot localizations per absolute frame across all datasets, with photobleaching
exponential decay fit overlay (`a + b*exp(-k*t)`). Marks dataset boundaries for
multi-dataset SMLDs.

Used by detectfit (raw fits) and filter (post-filter fits) steps.
"""
function _save_loc_per_frame(
        dir::String, smld::BasicSMLD;
        filename::String = "localizations_per_frame.png",
        title::String = "Localizations per Frame"
    )
    isempty(smld.emitters) && return nothing

    n_frames = smld.n_frames
    frame_counts, frames = _loc_per_frame(smld)
    n_total = length(frame_counts)
    bleach_result = _estimate_bleaching_rate(frame_counts, frames)

    fig = Figure(size = (900, 400))
    ax = Axis(fig[1, 1], xlabel = "Absolute Frame", ylabel = "Localizations", title = title)
    lines!(ax, 1:n_total, frame_counts, color = (:blue, 0.5), linewidth = 0.5, label = "Raw")

    if bleach_result !== nothing
        lines!(
            ax, bleach_result.valid_frames, bleach_result.smoothed,
            color = :blue, linewidth = 1.5, label = "Smoothed"
        )

        k = round(bleach_result.k_bleach, sigdigits = 3)
        tau = round(bleach_result.half_life, digits = 0)
        a = round(bleach_result.offset, sigdigits = 3)
        R2 = round(bleach_result.r_squared, digits = 3)
        fit_frames = 1:n_total
        fit_counts = bleach_result.N_0 .* exp.(-bleach_result.k_bleach .* fit_frames) .+ bleach_result.offset
        lines!(
            ax, fit_frames, fit_counts, color = :red, linewidth = 2, linestyle = :dash,
            label = "Fit: k=$k/frame, t1/2=$(Int(tau)), a=$a, R^2=$R2"
        )

        hlines!(ax, [bleach_result.offset], color = (:red, 0.3), linestyle = :dot, linewidth = 1)
    else
        hlines!(
            ax, [mean(frame_counts)], color = :red, linestyle = :dash,
            label = "mean ($(round(mean(frame_counts), digits = 1)))"
        )
    end

    axislegend(ax, position = :rt, framevisible = false, labelsize = 10)

    if smld.n_datasets > 1
        for ds in 2:smld.n_datasets
            vlines!(ax, [(ds - 1) * n_frames + 0.5], color = (:gray, 0.5), linestyle = :dash)
        end
    end

    save(joinpath(dir, filename), fig)
    return bleach_result
end

# ============================================================
# Sample frame planning (for overlay plots)
# ============================================================

"""
    _plan_sample_frames(ds_frame_counts::Vector{Int}, n_samples::Int=12)

Precompute which frames to sample across all datasets for overlay plots.
Always includes first and last absolute frames, with equal spacing between.

Returns `(plan, abs_frames)`:
- `plan::Dict{Int, Vector{Int}}`: dataset index → local frame indices to capture
- `abs_frames::Vector{Int}`: absolute frame numbers for display labels (in order)
"""
function _plan_sample_frames(ds_frame_counts::Vector{Int}, n_samples::Int = 12)
    total = sum(ds_frame_counts)
    total == 0 && return Dict{Int, Vector{Int}}(), Int[]

    n = min(n_samples, total)
    abs_targets = unique([round(Int, x) for x in range(1, total, length = n)])

    cumulative = cumsum(ds_frame_counts)
    plan = Dict{Int, Vector{Int}}()
    abs_frames = Int[]

    for abs_frame in abs_targets
        ds = findfirst(c -> abs_frame <= c, cumulative)
        local_frame = ds == 1 ? abs_frame : abs_frame - cumulative[ds - 1]
        if !haskey(plan, ds)
            plan[ds] = Int[]
        end
        push!(plan[ds], local_frame)
        push!(abs_frames, abs_frame)
    end

    return (plan, abs_frames)
end

# ============================================================
# Output helpers (used by all step save functions)
# ============================================================

"""
    step_outdir(outdir, step_number, cfg) -> Union{String, Nothing}

Compute output directory for a step: `outdir/02_filter/`.
Returns nothing if outdir is nothing.
"""
function step_outdir(outdir::Union{String, Nothing}, step_number::Int, cfg::SMLMCore.AbstractSMLMConfig)
    outdir === nothing && return nothing
    return joinpath(outdir, "$(lpad(step_number, 2, '0'))_$(step_name(cfg))")
end

"""Save step config to `config.toml` in the step output directory."""
function _save_config!(dir::String, cfg::SMLMCore.AbstractSMLMConfig)
    filepath = joinpath(dir, "config.toml")
    return open(filepath, "w") do io
        println(io, "# $(nameof(typeof(cfg)))")
        println(io, "type = \"$(nameof(typeof(cfg)))\"")
        _write_config_fields!(io, cfg)
    end
end

"""Check if a value is a config-like struct (has fields, not a primitive/collection)."""
_is_config_struct(v) = isstructtype(typeof(v)) && !(v isa Union{Number, String, Symbol, AbstractArray, AbstractDict, Tuple, SMLMCore.AbstractCamera})

"""
    _toml_value(v) -> String

Render a scalar config/info value as a syntactically valid TOML value string.

The pipeline writes `config.toml` / `info.toml` provenance records with a hand-rolled
serializer; without this, common config value types emit invalid TOML: tuples render as
`(500.0, Inf)` (parens aren't TOML, `Inf` must be `inf`), ranges as `1:19`, symbol vectors
as `[:red, :blue]`, and strings interpolate unescaped `"`/`\\`. Routing every scalar emit
through `_toml_value` guarantees the `.toml` files parse back.

Mapping:
- `AbstractString` → escaped TOML basic string (quotes `"`, escapes `\\ " \\n \\t \\r`).
- `Symbol` → quoted string.
- `Bool` → `"true"`/`"false"` (checked before `Integer`, since `Bool <: Integer`).
- `Integer` → decimal.
- `AbstractFloat` → decimal, with `Inf`/`NaN` mapped to TOML `inf`/`-inf`/`nan`.
- `AbstractRange` → quoted string form (e.g. `"1:19"`; not materialized).
- `Tuple`/`AbstractVector` → TOML array, elements recursed (e.g. `(500.0, Inf)` → `[500.0, inf]`).
- anything else → its `string(...)` form, quoted, so nothing is ever emitted raw/invalid.
"""
function _toml_value(v)::String
    if v isa AbstractString
        # Multi-pair `replace` matches simultaneously (each source char examined once),
        # so backslash-escaping doesn't re-escape the backslashes it introduces.
        s = replace(
            String(v),
            "\\" => "\\\\",
            "\"" => "\\\"",
            "\n" => "\\n",
            "\t" => "\\t",
            "\r" => "\\r"
        )
        return "\"" * s * "\""
    elseif v isa Symbol
        return _toml_value(String(v))
    elseif v isa Bool                       # before Integer: Bool <: Integer in Julia
        return v ? "true" : "false"
    elseif v isa Integer
        return string(v)
    elseif v isa AbstractFloat
        return isinf(v) ? (v > 0 ? "inf" : "-inf") : (isnan(v) ? "nan" : string(v))
    elseif v isa AbstractRange              # before AbstractVector: AbstractRange <: AbstractVector
        return _toml_value(string(v))
    elseif v isa Tuple || v isa AbstractVector
        return "[" * join(map(_toml_value, v), ", ") * "]"
    else
        return _toml_value(string(v))
    end
end

"""
Write config fields to TOML. Nested structs become `[section]` blocks.

`table_prefix` is prepended to a nested section's table header (e.g.
`"steps."` so `[strategy]` becomes `[steps.strategy]`), which in TOML attaches
the table to the most recently opened `[[steps]]` array-of-tables element
instead of floating at the document root. Callers writing a single config to
its own file (the common case) leave it at the default `""`; only the
multi-target writer, which packs several steps' `[[steps]]` entries into one
file, needs it.
"""
# TOML bare keys are limited to A-Z a-z 0-9 _ -; anything else (e.g. upstream
# field names like `σ_loc`) must be written as a quoted key or the file won't parse.
_toml_key(k) = (s = string(k); occursin(r"^[A-Za-z0-9_-]+$", s) ? s : "\"" * escape_string(s) * "\"")

function _write_config_fields!(io::IO, cfg; section::String = "", table_prefix::String = "")
    # Two passes. A TOML table owns every key written after its header, so this struct's
    # plain keys go first and its nested tables after them; in one pass, a key that
    # followed a nested table would parse as a member of that table.
    nested = Symbol[]
    for f in fieldnames(typeof(cfg))
        v = getfield(cfg, f)
        v isa SMLMCore.AbstractCamera && continue
        v === nothing && continue
        if _is_config_struct(v)
            push!(nested, f)
        else
            # Every scalar value goes through _toml_value for valid TOML
            # (escaped strings, tuple/range/vector arrays, inf/nan floats).
            println(io, "$(_toml_key(f)) = $(_toml_value(v))")
        end
    end
    for f in nested
        v = getfield(cfg, f)
        key = section == "" ? string(f) : "$(section).$(f)"
        # Nested config -> TOML section. The header carries the full key path so a
        # config nested two deep lands under its parent table, not at the root.
        path = section == "" ? [string(f)] : [split(section, '.')..., string(f)]
        println(io, "\n[$(table_prefix)$(join(_toml_key.(path), '.'))]")
        v isa NamedTuple || println(io, "type = \"$(nameof(typeof(v)))\"")
        _write_config_fields!(io, v; section = key, table_prefix = table_prefix)
    end
    return
end

"""
    _save_info!(dir::String, info; section::String="")

Write upstream Info struct fields to `info.toml` in TOML format.

Writes scalar fields (numbers, bools, strings, symbols, tuples of scalars).
Skips complex fields (arrays, dicts, structs like BasicSMLD, models) and fields that
are `nothing` (the key is absent, matching `config.toml`).

When `section` is empty, writes a fresh file with type header.
When `section` is provided, appends a `[section]` block.
"""
function _save_info!(dir::String, info; section::String = "")
    filepath = joinpath(dir, "info.toml")
    return open(filepath, section == "" ? "w" : "a") do io
        if section == ""
            println(io, "# Upstream package info")
            println(io, "type = \"$(nameof(typeof(info)))\"")
        else
            println(io, "\n[$(_toml_key(section))]")
        end
        for f in fieldnames(typeof(info))
            v = getfield(info, f)
            _write_info_field!(io, f, v)
        end
    end
end

"""Write a single field to info.toml, skipping complex types."""
function _write_info_field!(io::IO, name::Symbol, v::Number)
    # Bool <: Number, so this method also handles true/false. _toml_value maps
    # Inf/NaN floats to TOML inf/nan (a raw `Inf` would otherwise be invalid TOML).
    return println(io, "$(_toml_key(name)) = $(_toml_value(v))")
end
function _write_info_field!(io::IO, name::Symbol, v::String)
    return println(io, "$(_toml_key(name)) = $(_toml_value(v))")
end
function _write_info_field!(io::IO, name::Symbol, v::Symbol)
    return println(io, "$(_toml_key(name)) = $(_toml_value(v))")
end
function _write_info_field!(io::IO, ::Symbol, ::Nothing)
    # Omit the key entirely, exactly as the config writer does for `nothing` fields.
    # Emitting the string "nothing" made a key's TOML type flip between runs
    # (`p2_estimate = "nothing"` vs `p2_estimate = 0.146`), breaking any batch parser.
end
function _write_info_field!(io::IO, name::Symbol, v::Tuple)
    # Only write tuples of scalars; _toml_value escapes/renders each element as valid TOML.
    return if all(x -> x isa Union{Number, Bool, String, Symbol}, v)
        println(io, "$(_toml_key(name)) = $(_toml_value(v))")
    end
    # Skip tuples containing complex types
end
function _write_info_field!(io::IO, ::Symbol, ::Any)
    # Skip: AbstractVector, AbstractArray, AbstractDict, complex structs
end

# ============================================================
# Step SMLD checkpointing (opt-in via checkpoint=true on analyze())
# ============================================================

"""
    _save_step_smld(dir, smld; filename, kwargs...)

Persist a step's output SMLD as a versioned HDF5 file via `save_smld` so
downstream iteration (e.g., diagnostic plots, parameter sweeps, BaGoL re-runs) can
resume without re-running the upstream pipeline:

```julia
smld = load_smld("path/smld_corrected.h5")   # full BasicSMLD with camera, n_frames, n_datasets
```

Keyword arguments are passed to `save_smld` (e.g., `drift_model=drift_model`). The
drift model is stored as its coefficients and comes back from `load_smld` as a
`Dict` in `metadata["drift_correction"]`, not as a model object.

No-op if `dir` is nothing.
"""
function _save_step_smld(
        dir::Union{String, Nothing}, smld::BasicSMLD;
        filename::String = "smld.h5",
        kwargs...
    )
    dir === nothing && return nothing
    mkpath(dir)   # ensure the step dir exists (some steps gate their own mkpath behind verbosity)
    path = joinpath(dir, filename)
    save_smld(path, smld; kwargs...)
    return path
end

# ============================================================
# Pipeline cache helpers (inter-step data passing via filesystem)
# ============================================================

"""
    cache_dir(outdir) -> Union{String, Nothing}

Returns `joinpath(outdir, ".cache")` or nothing if outdir is nothing.
"""
cache_dir(outdir::Union{String, Nothing}) = outdir === nothing ? nothing : joinpath(outdir, ".cache")

"""
    save_cache(outdir, filename; kwargs...)

Save data to `outdir/.cache/filename` via JLD2. No-op if outdir is nothing.
"""
function save_cache(outdir::Union{String, Nothing}, filename::String; kwargs...)
    outdir === nothing && return nothing
    dir = cache_dir(outdir)
    mkpath(dir)
    path = joinpath(dir, filename)
    JLD2.jldsave(path; kwargs...)
    return path
end

"""
    load_cache(outdir, filename) -> Union{Dict, Nothing}

Load data from `outdir/.cache/filename` via JLD2. Returns nothing if missing or outdir is nothing.
"""
function load_cache(outdir::Union{String, Nothing}, filename::String)
    outdir === nothing && return nothing
    dir = cache_dir(outdir)
    dir === nothing && return nothing
    path = joinpath(dir, filename)
    isfile(path) || return nothing
    return JLD2.load(path)
end
