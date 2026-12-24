# Two molecules fitted as one: how to recognize such a fit, and how many to expect.
#
# Two molecules that emit in the same frame closer than about three PSF widths are often fitted
# as one spot between them. The fitted width shows it: the spot is wider than a single molecule
# by more than a single molecule's width can scatter. The p-value does not show it as safely:
# light from a neighbor at the edge of the box, or a PSF that is not Gaussian, lowers the p-value
# of good fits too.

# How many uncertainties above the usual width a single molecule may lie. A choice: 1 single
# molecule in 700 lies higher by chance.
const _WIDTH_RULE_LIMIT = 3.0

# The least spread of the widths, as a share of the usual width. A choice: the spread is measured
# on the narrow side, but depth only widens. A molecule 200 nm out of focus is about 6 % wider
# (NA 1.4), three times this value. A larger value keeps more of the molecules farther out of
# focus and finds fewer fused fits.
const _LEAST_WIDTH_SPREAD = 0.02

# The fits the usual width is measured on. The numbers are choices, tried on simulated movies with
# noise fits, a bright edge of the illuminated area, clusters, blur, depth and up to 3 molecules
# per um2 per frame.
const _PRECISE_WIDTH = 0.1      # width error, as a share of the width: noise fits have more
const _MIN_WIDTH_FITS = 200     # fewer fits this precise: the most precise ones, up to this many
const _MAX_WIDTH_FITS = 500     # more than this: the same number from every place of the image
const _PLACE_WIDTHS = 4         # side of a place, in median widths
const _NARROWER_SHARE = 0.05    # a larger share of clearly narrower fits: the width is not a molecule's
const _CLEARLY_NARROWER = 0.25  # by this share of the width: more than focus or a neighbor does

# A fit is isolated when no other fit of its frame lies within this many widths: farther away, a
# neighbor adds no light to a fitting box.
const _ISOLATED_WIDTHS = 8

"""
    WidthRule

The width of single molecules in one dataset, measured by `_measure_width_rule`, in microns:
`usual`, the width in focus, and `spread`, how much widths vary beyond the fits' own errors
(motion, a PSF that changes over the field), at least 2 % of `usual`. `n_fits` counts the fits
both were measured on.

A fit of width `w` and reported width error `e` passes when
`w <= usual + 3 * hypot(e * (usual / w)^2, spread)`.
"""
struct WidthRule
    usual::Float64
    spread::Float64
    n_fits::Int
end

# The width error that a single molecule of the usual width would have with the light of this fit.
# The reported error belongs to the fitted width and grows with it: with the photons N and the
# background b per pixel held, the information on the width s of a Gaussian spot over a flat
# background is proportional to N^2 / (b s^4), so its error grows as s^2. A spot of two molecules
# would otherwise excuse itself by its own width. In a box of 9 pixels with the background fitted
# too, the power is 2 to 2.4 for a width of 1.3 pixels and 2.8 to 3.3 for 1.7 (background 2 to 80),
# so the square corrects too little rather than too much. Without background it is 1.5. The limit
# of 3 uncertainties holds while the error is below about a tenth of the width; above, the scatter
# is skewed to wide spots and more than 1 in 700 single molecules fail (2 to 4 % at an error of 12 %).
_single_error(usual, w, err) = err * (usual / w)^2

# How far a width lies above the usual one, in uncertainties. The filter's limit is 3. A width
# whose error is not finite says nothing about the molecule: Inf, so it does not pass.
_width_excess(rule::WidthRule, w, err) =
    isfinite(err) ? (w - rule.usual) / hypot(_single_error(rule.usual, w, err), rule.spread) : Inf

# The middle of the narrowest interval that holds half of the sorted values.
function _half_sample_center(sorted)
    m = length(sorted) ÷ 2
    m == 0 && return Float64(first(sorted))
    _, k = findmin(i -> sorted[i + m] - sorted[i], 1:(length(sorted) - m))
    return (sorted[k] + sorted[k + m]) / 2
end

# The spread that, joined with the errors, makes the widths below `usual` scatter as a normal
# distribution does (median of |z| = 0.6745). Only the narrow side is used: fits of two molecules
# lie on the wide side.
function _extra_width_spread(w, err, usual)
    below = findall(<(usual), w)
    isempty(below) && return 0.0
    d = usual .- w[below]
    e = _single_error.(usual, w[below], err[below])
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
    _measure_width_rule(widths, errors, places, isolated) -> Union{WidthRule, Nothing}

Measure the width of single molecules on fits of which many may be something else. `places` says
for each fit which square of the image it lies in.

1. Take the fits with a precise width, which leaves out noise; of these the `isolated` ones if
   there are enough, since a neighbor's light makes a spot look narrower; and the same number from
   every place. An edge of the illuminated area is fitted at the same places in every frame and
   can outnumber the molecules, but it fills few places.
2. Take their most common width. Nothing real is narrower than a single molecule in focus, so
   when more than 5 % are narrower by more than a quarter and their errors, that width belongs to
   an edge or to fused fits: repeat with the narrower ones.
3. Refine it as the median of the widths that agree with it, and measure the spread.

`nothing` when no fit has a positive finite width and error.
"""
function _measure_width_rule(widths, errors, places, isolated)
    use = findall(i -> isfinite(widths[i]) && widths[i] > 0 && isfinite(errors[i]) && errors[i] > 0, eachindex(widths))
    isempty(use) && return nothing
    relative = errors[use] ./ widths[use]
    n = max(count(<=(_PRECISE_WIDTH), relative), min(_MIN_WIDTH_FITS, length(use)))
    use = use[partialsortperm(relative, 1:n)]
    count(isolated[use]) >= _MIN_WIDTH_FITS && filter!(i -> isolated[i], use)
    if length(use) > _MAX_WIDTH_FITS
        # Within a place, fits from all through the data, without regard to their width: multiples
        # of the golden ratio visit the indices evenly.
        sort!(use; by = i -> mod(i * 0.6180339887498949, 1))
        seen = Dict{eltype(places), Int}()
        rank = [seen[places[i]] = get(seen, places[i], 0) + 1 for i in use]
        use = use[sortperm(rank)[1:_MAX_WIDTH_FITS]]
    end
    w, e = Float64.(widths[use]), Float64.(errors[use])

    usual = _half_sample_center(sort(w))
    while true
        narrower = findall(i -> usual - w[i] > hypot(_WIDTH_RULE_LIMIT * e[i], _CLEARLY_NARROWER * usual), eachindex(w))
        length(narrower) > max(20, _NARROWER_SHARE * length(w)) || break
        w, e = w[narrower], e[narrower]
        usual = _half_sample_center(sort(w))
    end
    for _ in 1:3
        agree = [abs(w[i] - usual) <= _WIDTH_RULE_LIMIT * hypot(_single_error(usual, w[i], e[i]), _LEAST_WIDTH_SPREAD * usual) for i in eachindex(w)]
        any(agree) && (usual = median(w[agree]))
    end
    spread = max(_extra_width_spread(w, e, usual), _LEAST_WIDTH_SPREAD * usual)
    return WidthRule(usual, spread, length(w))
end

# The fitted widths of a population and their reported errors, one pair of fields per axis (`:σ`,
# or `:σx` and `:σy`); empty when the fit had a fixed width or the emitters carry none.
function _width_fields(emitters)
    isempty(emitters) && return ()
    e = first(emitters)
    hasproperty(e, :σ) && hasproperty(e, :σ_σ) && return ((width = :σ, error = :σ_σ),)
    all(f -> hasproperty(e, f), (:σx, :σy, :σ_σx, :σ_σy)) || return ()
    return ((width = :σx, error = :σ_σx), (width = :σy, error = :σ_σy))
end

# Whether each fit has no other fit of the same frame and dataset within `distance`.
function _isolated(emitters, distance)
    alone = trues(length(emitters))
    order = sortperm(emitters; by = e -> (e.dataset, e.frame, e.x))
    for a in eachindex(order)
        p = emitters[order[a]]
        for b in (a + 1):length(order)
            q = emitters[order[b]]
            (q.dataset == p.dataset && q.frame == p.frame && q.x - p.x <= distance) || break
            hypot(q.x - p.x, q.y - p.y) <= distance && (alone[order[a]] = alone[order[b]] = false)
        end
    end
    return alone
end

"""
    _width_rules(emitters) -> Vector{(; width, error, rules)}

The width rules of a set of fits: one entry per free width, naming the width's field, its error's
field and the `WidthRule` of each dataset by number, since the focus can differ between datasets.
A dataset gets the rule measured on all datasets together when it has fewer than $_MIN_WIDTH_FITS
fits, or when its own width is wider by more than a quarter: then most of its fits are not molecules.
Empty when the fits have no free width, or none with a positive error (files of older versions).
"""
function _width_rules(emitters)
    out = NamedTuple{(:width, :error, :rules), Tuple{Symbol, Symbol, Dict{Int, WidthRule}}}[]
    fields = _width_fields(emitters)
    isempty(fields) && return out
    members = Dict{Int, Vector{Int}}()
    foreach(i -> push!(get!(members, emitters[i].dataset, Int[]), i), eachindex(emitters))
    for f in fields
        w = Float64[getproperty(e, f.width) for e in emitters]
        s = Float64[getproperty(e, f.error) for e in emitters]
        positive = filter(x -> isfinite(x) && x > 0, w)
        isempty(positive) && return empty!(out)
        side = _PLACE_WIDTHS * median(positive)
        places = [(floor(Int, e.x / side), floor(Int, e.y / side)) for e in emitters]
        precise = findall(i -> s[i] <= _PRECISE_WIDTH * w[i], eachindex(w))
        isolated = falses(length(w))      # from other precise fits: noise is no neighbor
        isolated[precise] = _isolated(emitters[precise], _ISOLATED_WIDTHS * median(positive))
        pooled = _measure_width_rule(w, s, places, isolated)
        pooled === nothing && return empty!(out)
        rules = Dict{Int, WidthRule}()
        for (d, m) in members
            own = length(members) > 1 && length(m) >= _MIN_WIDTH_FITS ? _measure_width_rule(w[m], s[m], places[m], isolated[m]) : nothing
            rules[d] = own === nothing || own.usual > (1 + _CLEARLY_NARROWER) * pooled.usual ? pooled : own
        end
        push!(out, (; f.width, f.error, rules))
    end
    return out
end

# How far each width of a fit lies above the usual one of its dataset, in uncertainties.
_width_excess(e, r::NamedTuple) = _width_excess(r.rules[e.dataset], getproperty(e, r.width), getproperty(e, r.error))

_passes_width_rules(e, rules) = all(r -> _width_excess(e, r) <= _WIDTH_RULE_LIMIT, rules)

# Two molecules that share an area of this many squared widths end up in one fit: the share of
# fused fits is about 1 - exp(-area * density). Measured on simulated movies (0.02 to 0.8 active
# molecules per um2 per frame, widths of 0.9 and 1.3 pixels, background 2 to 50).
const _FUSION_AREA_WIDTHS2 = 40

# Only fits that look like one molecule count as active molecules: they pass the width rule and
# their width error is at most this share of the width. A choice.
const _COUNTED_WIDTH_ERROR = 0.2

# Expected shares of fused fits above which the detection report warns. Choices, from simulated
# movies: the shares at 0.1 and 0.3 evenly spread active molecules per um2 per frame (width
# 0.13 um). At the first BaGoL finds about twice too many molecules without a filter, at the
# second clusters lose about a tenth of theirs with any filter.
const _FUSED_SHARE_WARNING = 0.04
const _FUSED_SHARE_CLUSTER_WARNING = 0.1

# The usual width and the width that detection was set to may differ by this factor. Beyond it,
# either the setting is wrong or most fits are not molecules. A choice.
const _WIDTH_MISMATCH = 1.5

"""
    _active_neighbors(molecules, area, n_frames) -> Vector{Float64}

The mean number of other molecules that are active in the same frame within `area` (um2) around a
molecule, for up to 5000 of the `molecules` of one dataset. Counted in all frames: how often
another molecule is seen near this place says how often one is there to be fused with. This holds
for molecules in clusters, where the average over the image does not. Fits within five position
errors are left out, since they are the same molecule in other frames.
"""
function _active_neighbors(molecules, area, n_frames)
    radius = sqrt(area / pi)
    xy = [getproperty(m, f) for f in (:x, :y), m in molecules]
    tree = KDTree(xy)
    return map(unique(round.(Int, range(1, length(molecules); length = min(5000, length(molecules)))))) do i
        same = min(5 * max(molecules[i].σ_x, molecules[i].σ_y), radius / 2)
        n = inrangecount(tree, xy[:, i], radius) - inrangecount(tree, xy[:, i], same)
        n / n_frames * area / (area - pi * same^2)
    end
end

"""
    _fused_fit_stats(smld, frames_per_dataset, psf_sigma) -> FusedFitStats

Measure `FusedFitStats` on the raw fits. `psf_sigma` (microns) is the width detection was set to.
Fits without a free width cannot be told from noise or from fused fits: all values stay NaN.
"""
function _fused_fit_stats(smld::BasicSMLD, frames_per_dataset, psf_sigma)
    emitters = smld.emitters
    rules = _width_rules(emitters)
    isempty(rules) && return FusedFitStats()
    usual(d) = mean(r.rules[d].usual for r in rules)      # the mean of the two axes
    datasets = sort!(collect(keys(first(rules).rules)))
    widths = usual.(datasets)
    passes = [_passes_width_rules(e, rules) for e in emitters]
    stats = (;
        usual_width = median(widths), narrowest_width = minimum(widths), widest_width = maximum(widths),
        width_spread = median(mean(r.rules[d].spread for r in rules) for d in datasets),
        set_width = Float64(something(psf_sigma, NaN)), wide = 1 - mean(passes),
    )
    mismatch = FusedFitStats(; stats...)
    _width_mismatch(mismatch) && return mismatch

    precise = [all(r -> getproperty(e, r.error) <= _COUNTED_WIDTH_ERROR * getproperty(e, r.width), rules) for e in emitters]
    molecules = emitters[passes .& precise]
    xe, ye = smld.camera.pixel_edges_x, smld.camera.pixel_edges_y
    density = length(molecules) / ((last(xe) - first(xe)) * (last(ye) - first(ye)) * sum(frames_per_dataset))
    local_density, expected_fused, n = 0.0, 0.0, 0
    for d in datasets
        own = filter(m -> m.dataset == d, molecules)
        length(own) < 2 && continue
        area = _FUSION_AREA_WIDTHS2 * usual(d)^2
        near = _active_neighbors(own, area, frames_per_dataset[d])
        local_density += length(own) * mean(near) / area
        expected_fused += length(own) * mean(x -> 1 - exp(-x), near)
        n += length(own)
    end

    alone = passes .& _isolated(emitters, _ISOLATED_WIDTHS * stats.usual_width)
    low = _has_pvalue(emitters) && any(alone) ? mean(emitters[i].pvalue < 1.0e-3 for i in findall(alone)) : NaN
    return FusedFitStats(;
        stats..., density, local_density = local_density / n, counted = length(molecules) / length(emitters),
        expected_fused = expected_fused / n, n_isolated = count(alone), isolated_low_pvalue = low
    )
end

# The fits' usual width is far from the one detection was set to (when it was set).
_width_mismatch(s::FusedFitStats) = !(isnan(s.usual_width) || isnan(s.set_width)) &&
    !(1 / _WIDTH_MISMATCH <= s.usual_width / s.set_width <= _WIDTH_MISMATCH)

# Single molecules fail a p-value cut of 0.001 too, by more than the 2 % (a choice) that are
# worth no remark.
_pvalue_unusable(s::FusedFitStats) = s.n_isolated >= 50 && s.isolated_low_pvalue > 0.02

# The warnings of the detection report, as sentences; empty when molecules are sparse.
function _crowding_warnings(s::FusedFitStats)
    out = String[]
    nm(x) = round(Int, 1000 * x)
    _width_mismatch(s) && push!(
        out, "The usual fitted width is $(nm(s.usual_width)) nm, but detection was set to $(nm(s.set_width)) nm (BoxerConfig psf_sigma). " *
            "Either the setting is wrong, or most fits are not single molecules, such as the edge of the illuminated area. " *
            "Crowding is not estimated, and FilterConfig(psf_sigma = :single) would measure the wrong width."
    )
    s.expected_fused > _FUSED_SHARE_WARNING && push!(
        out, "Crowded: about $(round(Int, 100 * s.expected_fused))% of the fits are expected to hold two or more molecules. " *
            "BaGoL reports many of them as extra molecules. FilterConfig(psf_sigma = :single) before frame connection removes those it can tell by their width. " *
            "(An edge of the illuminated area that is fitted in every frame raises this number: see detection_overlay.png.)"
    )
    s.expected_fused > _FUSED_SHARE_CLUSTER_WARNING && push!(
        out, "Very crowded: of molecules on at the same time in a cluster at most one is counted whatever the filter, so counts in clusters " *
            "are low. Fewer active molecules per frame is the remedy."
    )
    return out
end

# The section "Crowding and Fused Fits" of the detection report.
function _write_fused_fit_stats(io::IO, s::FusedFitStats)
    pct(x) = "$(round(100 * x, digits = 1))%"
    nm(x) = "$(round(1000 * x, digits = 1)) nm"
    println(io, "")
    println(io, "## Crowding and Fused Fits")
    if isnan(s.usual_width)
        println(io, "- Not available: the fits have no free width (as GaussianXYNBS has), which tells molecules from noise and from fused fits")
        return
    end
    range = s.widest_width > 1.02 * s.narrowest_width ? " ($(nm(s.narrowest_width)) to $(nm(s.widest_width)) over the datasets)" : ""
    println(io, "- **Usual width of a single molecule**: $(nm(s.usual_width))$range, spread $(nm(s.width_spread))")
    println(io, "- **Fits wider than a single molecule**: $(pct(s.wide)); `FilterConfig(psf_sigma = :single)` removes them")
    if !isnan(s.expected_fused)
        println(io, "- **Active molecules per µm² per frame**: $(round(s.density, sigdigits = 3)) over the image, $(round(s.local_density, sigdigits = 3)) around the average molecule ($(pct(s.counted)) of the fits have the width of one molecule and are counted)")
        println(io, "- **Expected share of fits holding two or more molecules**: about $(pct(s.expected_fused)), from the molecules seen at the same place in other frames")
    end
    if !isnan(s.isolated_low_pvalue)
        println(io, "- **p-value below 0.001 among isolated fits of usual width**: $(pct(s.isolated_low_pvalue)) (0.1% for single molecules that the PSF model and the camera calibration describe)")
        _pvalue_unusable(s) && println(
            io, "- **A p-value filter would remove these single molecules too**. Causes: neighbors too dim to be detected, " *
                "an uneven background such as the edge of the illuminated area, a PSF that differs from the model, a camera calibration that is off, or motion during a frame."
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
