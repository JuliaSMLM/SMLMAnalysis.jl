# Two molecules fitted as one: how to recognize such a fit, and how many to expect.
#
# Two molecules that emit in the same frame closer than about three PSF widths are often fitted
# as one spot between them. The fitted width shows it: the spot is wider than a single molecule
# by more than its own uncertainty. The p-value does not show it as safely: light from a neighbor
# at the edge of the box, or a PSF that is not Gaussian, lowers the p-value of good fits too.

# A fit is isolated when no other fit of its frame lies within this many median widths (about
# 1 um for a width of 0.13 um): farther away, a neighbor adds no light to a fitting box.
const _ISOLATED_WIDTHS = 8

# With fewer isolated fits than this, the usual width is measured on all fits.
const _MIN_ISOLATED = 50

# The usual width and its spread are measured on fits whose reported width error is at most this
# share of the width. Dim fits and fits of noise have widths of any size with errors of a third of
# the width or more; where they are many, as with a low detection threshold, they would set the
# spread, and the rule would then remove nothing. When few fits are this precise, the
# 200 most precise ones are used.
const _PRECISE_WIDTH = 0.1
const _MIN_PRECISE = 200

# The least spread of the widths, as a share of the usual width. The spread is measured on the
# narrow side, but depth only widens: a molecule 200 nm out of focus is about 6 % wider (NA 1.4),
# which is three times this value. Smaller values drop such molecules when they are bright;
# between 0.02 and 0.05 the good fits lost change by 2 points at most.
const _LEAST_WIDTH_SPREAD = 0.02

# How many uncertainties above the usual width a single molecule may lie.
const _WIDTH_RULE_LIMIT = 3.0

"""
    WidthRule

The width of single molecules measured on one set of fits by `_measure_width_rule`, in microns:
`usual`, the most common fitted width, and `spread`, how much widths vary beyond the errors the
fits report (depth, motion, a PSF that changes over the field), at least 2 % of `usual`. A fit of
width `w` and reported width error `e` passes when `w <= usual + 3 * hypot(e, spread)`.
`n_isolated` counts the isolated fits both were measured on, those with a precise width; 0 means
that too few fits were isolated and the others were used too.
"""
struct WidthRule
    usual::Float64
    spread::Float64
    n_isolated::Int
end

# How far a width lies above the usual one, in uncertainties. The filter's limit is 3. A width
# whose error is not finite says nothing about the molecule: Inf, so it does not pass.
_width_excess(rule::WidthRule, w, err) = isfinite(err) ? (w - rule.usual) / hypot(err, rule.spread) : Inf

# The middle of the narrowest interval that holds half of the sorted values.
function _half_sample_center(sorted)
    m = length(sorted) ÷ 2
    m == 0 && return Float64(first(sorted))
    _, k = findmin(i -> sorted[i + m] - sorted[i], 1:(length(sorted) - m))
    return (sorted[k] + sorted[k + m]) / 2
end

# The spread that, joined with the reported errors, makes the widths below `usual` scatter as a
# normal distribution does (median of |z| = 0.6745). Only the narrow side is used: fits of two
# molecules lie on the wide side.
function _extra_width_spread(w, err, usual)
    below = findall(<(usual), w)
    isempty(below) && return 0.0
    d = usual .- w[below]
    e = err[below]
    too_wide(s) = median(d ./ hypot.(e, s)) > 0.6744897501960817
    too_wide(0.0) || return 0.0
    lo, hi = 0.0, maximum(d) / 0.6744897501960817
    for _ in 1:40
        mid = (lo + hi) / 2
        too_wide(mid) ? (lo = mid) : (hi = mid)
    end
    return (lo + hi) / 2
end

"""
    _measure_width_rule(widths, errors, isolated) -> Union{WidthRule, Nothing}

Measure the usual width and its spread on the `isolated` fits (a Bool per fit) whose width error
is at most $(round(Int, 100 * _PRECISE_WIDTH)) % of the width, or on the $_MIN_PRECISE most precise when fewer are. When fewer than
$_MIN_ISOLATED fits are isolated, all fits count as isolated. Fits without a positive finite width
and error are left out; `nothing` when none is left.
"""
function _measure_width_rule(widths, errors, isolated)
    good = [isfinite(w) && w > 0 && isfinite(e) && e > 0 for (w, e) in zip(widths, errors)]
    any(good) || return nothing
    enough = count(good .& isolated) >= _MIN_ISOLATED
    use = findall(enough ? good .& isolated : good)
    relative = errors[use] ./ widths[use]
    n = max(count(<=(_PRECISE_WIDTH), relative), min(_MIN_PRECISE, length(use)))
    precise = use[partialsortperm(relative, 1:n)]
    w = Float64.(widths[precise])
    e = Float64.(errors[precise])
    usual = _half_sample_center(sort(w))
    spread = max(_extra_width_spread(w, e, usual), _LEAST_WIDTH_SPREAD * usual)
    return WidthRule(usual, spread, enough ? n : 0)
end

"""
    _frame_neighbors(emitters, near, far) -> (; nearest, n_between)

For every fit, the distance to the nearest other fit of the same frame of the same dataset (Inf
when none is within `far`), and the number of fits between `near` and `far` from it (microns).
"""
function _frame_neighbors(emitters, near, far)
    nearest = fill(Inf, length(emitters))
    n_between = zeros(Int, length(emitters))
    order = sortperm(emitters; by = e -> (e.dataset, e.frame, e.x))
    for a in eachindex(order)
        i = order[a]
        p = emitters[i]
        for b in (a + 1):length(order)
            j = order[b]
            q = emitters[j]
            (q.dataset == p.dataset && q.frame == p.frame && q.x - p.x <= far) || break
            d = hypot(q.x - p.x, q.y - p.y)
            d <= far || continue
            nearest[i] = min(nearest[i], d)
            nearest[j] = min(nearest[j], d)
            if d >= near
                n_between[i] += 1
                n_between[j] += 1
            end
        end
    end
    return (; nearest, n_between)
end

# The fitted widths of a population and their reported errors, one pair of vectors per axis
# (`:σ`, or `:σx` and `:σy`); empty when the fit had a fixed width or the emitters carry none.
function _width_axes(emitters)
    isempty(emitters) && return NamedTuple[]
    e1 = first(emitters)
    fields = hasproperty(e1, :σ) ? ((:σ, :σ_σ),) :
        hasproperty(e1, :σx) && hasproperty(e1, :σy) ? ((:σx, :σ_σx), (:σy, :σ_σy)) : ()
    return [
        (; width = w, error = s, w = Float64[getproperty(e, w) for e in emitters], e = Float64[getproperty(e, s) for e in emitters])
            for (w, s) in fields if hasproperty(e1, s)
    ]
end

"""
    _width_rules(emitters) -> Vector{(; width, error, rule)}

The width rule of a set of fits: one entry per free width (`:σ`, or `:σx` and `:σy`), naming the
width's field, its error's field and the `WidthRule` measured on them. Empty when the fits have
no free width, or none with a positive error (files of older versions).
"""
function _width_rules(emitters)
    axes = _width_axes(emitters)
    isempty(axes) && return NamedTuple[]
    all_widths = filter(w -> isfinite(w) && w > 0, reduce(vcat, [a.w for a in axes]))
    isempty(all_widths) && return NamedTuple[]
    far = _ISOLATED_WIDTHS * median(all_widths)
    isolated = _frame_neighbors(emitters, far, far).nearest .== Inf
    rules = [(; a.width, a.error, rule = _measure_width_rule(a.w, a.e, isolated)) for a in axes]
    return any(r -> r.rule === nothing, rules) ? NamedTuple[] : rules
end

_passes_width_rules(e, rules) =
    all(r -> _width_excess(r.rule, getproperty(e, r.width), getproperty(e, r.error)) <= _WIDTH_RULE_LIMIT, rules)

# Two molecules within this many squared widths of area of each other, or fewer, end up in one
# fit: the share of fused fits is about 1 - exp(-area * density). Measured on simulated movies
# (0.02 to 0.8 fits per um2 per frame, widths of 0.9 and 1.3 pixels, background 2 to 50): right
# within a factor of 1.5 for molecules of exponentially distributed brightness. Two to three times
# too high for a width of 1.7 pixels in a box of 9 pixels, which such pairs do not fit in.
const _FUSION_AREA_WIDTHS2 = 40

# The density counts the fits that look like one molecule: they pass the width rule, and their
# width error is at most this share of the width. Fits of noise, of uneven background and of the
# edge of the illuminated area do not, and can outnumber the molecules.
const _COUNTED_WIDTH_ERROR = 0.2

# Expected shares of fused fits above which the detection report warns: about 0.1 and 0.25 active
# molecules per um2 per frame at a PSF width of 0.13 um. Of the latter, 0.2 are counted, since
# fused fits are not.
const _FUSED_SHARE_WARNING = 0.06
const _FUSED_SHARE_CLUSTER_WARNING = 0.125

"""
    _fused_fit_stats(smld, n_frames_total, default_width) -> FusedFitStats

Measure `FusedFitStats` on the raw fits of `n_frames_total` frames. `default_width` (microns) sets
the distances for fits without a free width.
"""
function _fused_fit_stats(smld::BasicSMLD, n_frames_total::Int, default_width::Real)
    emitters = smld.emitters
    (isempty(emitters) || n_frames_total < 1) && return FusedFitStats()
    xe, ye = smld.camera.pixel_edges_x, smld.camera.pixel_edges_y
    rules = _width_rules(emitters)
    passes = [_passes_width_rules(e, rules) for e in emitters]      # all, without a free width
    precise = [all(r -> getproperty(e, r.error) <= _COUNTED_WIDTH_ERROR * getproperty(e, r.width), rules) for e in emitters]
    molecules = emitters[passes .& precise]
    counted = length(molecules) / length(emitters)
    density = length(molecules) / ((last(xe) - first(xe)) * (last(ye) - first(ye)) * n_frames_total)

    width = isempty(rules) ? Float64(default_width) : mean(r.rule.usual for r in rules)
    isfinite(width) && width > 0 || return FusedFitStats(; density, counted)
    near, far = _ISOLATED_WIDTHS * width, 2 * _ISOLATED_WIDTHS * width

    # The density a molecule sees: neighbors in the ring from `near` to `far`, for those whose
    # ring lies inside the image. Too few of them (a small image): the average over the image.
    inner = [first(xe) + far <= e.x <= last(xe) - far && first(ye) + far <= e.y <= last(ye) - far for e in molecules]
    local_density = count(inner) < _MIN_ISOLATED ? density :
        mean(view(_frame_neighbors(molecules, near, far).n_between, findall(inner))) / (pi * (far^2 - near^2))

    is_3d = hasproperty(first(emitters), :z)   # their width depends on depth: not calibrated
    expected_fused = is_3d ? NaN : 1 - exp(-_FUSION_AREA_WIDTHS2 * width^2 * local_density)

    isolated = _frame_neighbors(emitters, near, near).nearest .== Inf
    low = NaN
    if _has_pvalue(emitters) && any(isolated .& passes)
        low = mean(emitters[i].pvalue < 1.0e-3 for i in findall(isolated .& passes))
    end
    return FusedFitStats(;
        density, local_density, counted, expected_fused,
        usual_width = isempty(rules) ? NaN : width,
        width_spread = isempty(rules) ? NaN : mean(r.rule.spread for r in rules),
        wide = isempty(rules) ? NaN : 1 - mean(passes),
        n_isolated = count(isolated), isolated_low_pvalue = low
    )
end

# The p-value of isolated fits of usual width is below 0.001 for 1 in 1000 when the PSF and the
# camera calibration describe the data. Molecules too dim to be detected, and pairs too close to
# widen the spot, add up to about the expected share of fused fits.
_pvalue_unusable(s::FusedFitStats) =
    s.n_isolated >= _MIN_ISOLATED && s.isolated_low_pvalue > 0.02 + (isnan(s.expected_fused) ? 0.0 : s.expected_fused)

# The warnings of the detection report, as sentences; empty when molecules are sparse.
function _crowding_warnings(s::FusedFitStats)
    out = String[]
    s.expected_fused > _FUSED_SHARE_WARNING && push!(
        out, "Crowded: about $(round(Int, 100 * s.expected_fused))% of the fits are expected to hold two or more molecules. " *
            "BaGoL reports many of them as extra molecules. Remove them before frame connection: FilterConfig(psf_sigma = :single)."
    )
    s.expected_fused > _FUSED_SHARE_CLUSTER_WARNING && push!(
        out, "Very crowded: molecules on at the same time in a cluster are lost whatever the filter, so counts in clusters " *
            "are low by more than 10%. Fewer active molecules per frame is the remedy."
    )
    return out
end

# The section "Crowding and Fused Fits" of the detection report.
function _write_fused_fit_stats(io::IO, s::FusedFitStats)
    isnan(s.density) && return
    pct(x) = "$(round(100 * x, digits = 1))%"
    println(io, "")
    println(io, "## Crowding and Fused Fits")
    println(io, "- **Active molecules per µm² per frame**: $(round(s.density, sigdigits = 3)) over the image, $(round(s.local_density, sigdigits = 3)) around the average molecule ($(pct(s.counted)) of the fits have the width of one molecule and are counted)")
    isnan(s.expected_fused) ||
        println(io, "- **Expected share of fits holding two or more molecules**: about $(pct(s.expected_fused)), from the density around the average molecule")
    if isnan(s.usual_width)
        println(io, "- **Width rule**: not available, the fits have no free width")
    else
        println(io, "- **Usual width of a single molecule**: $(round(1000 * s.usual_width, digits = 1)) nm, spread $(round(1000 * s.width_spread, digits = 1)) nm")
        println(io, "- **Fits wider than a single molecule**: $(pct(s.wide)); `FilterConfig(psf_sigma = :single)` removes them")
    end
    if !isnan(s.isolated_low_pvalue)
        println(io, "- **p-value below 0.001 among isolated fits of usual width**: $(pct(s.isolated_low_pvalue)) (0.1% when the PSF model and the camera calibration describe the data)")
        _pvalue_unusable(s) && println(
            io, "- **Do not filter on the p-value**: single molecules fail it too. The real PSF differs from the model, " *
                "the camera calibration is off, or the molecules move during a frame."
        )
    end
    for w in _crowding_warnings(s)
        println(io, "- **Warning**: $w")
    end
    return
end

# In info.toml: one key per number, those that could not be measured left out.
function _write_info_field!(io::IO, name::Symbol, s::FusedFitStats)
    for f in fieldnames(FusedFitStats)
        v = getfield(s, f)
        v isa AbstractFloat && isnan(v) || _write_info_field!(io, Symbol(name, "_", f), v)
    end
    return
end
