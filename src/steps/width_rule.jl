# The width rule: which fits are wider than a single molecule.
#
# Two molecules that emit in the same frame closer than about three PSF widths are often fitted
# as one spot between them. The fitted width shows it: the spot is wider than a single molecule by
# more than a single molecule's width can scatter. The p-value does not show it as safely: light
# from a neighbor at the edge of the box, or a PSF that is not Gaussian, lowers the p-value of good
# fits too. `FilterConfig(psf_sigma = :single)` applies the rule; the detection report states it.

# How many uncertainties above the usual width a single molecule may lie. A choice: 1 single
# molecule in 700 lies higher by chance.
const _WIDTH_RULE_LIMIT = 3.0

# The least spread of the widths, as a share of the usual width. A choice: the spread is measured
# on the narrow side, but depth only widens. A molecule 200 nm out of focus is about 6 % wider
# (NA 1.4), three times this value.
const _LEAST_WIDTH_SPREAD = 0.02

# The usual width is looked for within this factor of the width detection was set to. A choice.
# Spots on the edge of the illuminated area are about twice as wide as a molecule, and bright
# single pixels less than half as wide.
const _WIDTH_WINDOW = 1.5

# It is measured on fits whose width error is at most this share of the width, which leaves out
# noise, and on no fewer than this many. Choices. A limit of 0.1 cut through the molecules of movies
# with a high background, whose errors lie there, and kept the narrow ones.
const _PRECISE_WIDTH = 0.2

# Where the widths it is measured on are typically less certain than this, the limit above cuts
# through dim molecules, and the usual width comes out too small; the detection report says so.
const _UNCERTAIN_WIDTH = 0.14
const _MIN_WIDTH_FITS = 20

# The filter warns when the rule drops more than this share of a dataset, or of the fits in a tenth
# of its frames, there no fewer than _MIN_DROPPED so that chance does not. Choices: molecules spread
# evenly reach the share at about 1 active molecule per um2 per frame.
const _LARGE_WIDE_SHARE = 0.25
const _MIN_DROPPED = 10

# Where a set of fits carries the PSF width that detection was set to, microns.
const _SET_WIDTH_KEY = "detection_psf_sigma"
_set_width(smld) = get(smld.metadata, _SET_WIDTH_KEY, nothing)

"""
    WidthRule

The width of a single molecule in one dataset, in microns: `usual`, and `spread`, how much widths
vary beyond the fits' own errors (motion, a PSF that changes over the field), at least 2 % of
`usual`. A fit of width `w` and reported width error `e` passes when
`w / usual - 1 <= 3 * hypot(e / w, spread / usual)`.

`spread` is NaN when the width could not be measured, and then every fit passes: `usual` is NaN
when too few fits have a precise width near the one detection was set to, and otherwise the most
common width, which lies at the end of the range searched.
"""
struct WidthRule
    usual::Float64
    spread::Float64
end

_is_measured(rule::WidthRule) = isfinite(rule.spread)

# The rule compares relative widths: how far, in percent, a width lies above the usual one, against
# the fit's own error in percent. The error in microns grows with the width, so a spot of two
# molecules would excuse itself by its own width. With the photons and the background held, it grows
# as the square of the width or faster. But noise that widens the fit of a single molecule also gives
# it more photons, and among fits of single molecules the error grows as the power 0.9 of the width
# at a PSF width of 1.0 pixel, 1.0 to 1.2 at 1.3 pixels and up to 1.6 at 1.7 pixels (simulated
# movies). The first power, a constant relative error, is a choice that spares good fits; with the
# square the rule dropped up to a fifth of the single molecules over a high background.
# The limit of 3 uncertainties holds while the error is below about a tenth of the width; above,
# the scatter is skewed to wide spots and more single molecules fail.
# All this is for boxes of 5 PSF widths or more. A box of 4 cuts wide spots off, so their error grows much faster, and the
# rule removes only a few percent of the fits of two molecules there; the detection page says so.

# How far a width lies above the usual one, in uncertainties. The filter's limit is 3. A width
# whose error is not finite says nothing about the molecule: Inf, so it does not pass.
function _width_excess(rule::WidthRule, w, err)
    _is_measured(rule) || return -Inf
    return isfinite(err) ? (w / rule.usual - 1) / hypot(err / w, rule.spread / rule.usual) : Inf
end

# The middle of the narrowest interval that holds half of the sorted values.
function _half_sample_center(sorted)
    m = length(sorted) ÷ 2
    m == 0 && return Float64(first(sorted))
    _, k = findmin(i -> sorted[i + m] - sorted[i], 1:(length(sorted) - m))
    return (sorted[k] + sorted[k + m]) / 2
end

# The spread that, joined with the errors, makes the widths below `usual` scatter as a normal
# distribution does (median of |z| = 0.6745), or its least value. Only the narrow side is used:
# fits of two molecules lie on the wide side.
function _width_spread(w, err, usual)
    least = _LEAST_WIDTH_SPREAD
    below = findall(<(usual), w)
    isempty(below) && return least * usual
    d = 1 .- w[below] ./ usual
    e = err[below] ./ w[below]
    too_wide(s) = median(d ./ hypot.(e, s)) > 0.6744897501960817
    too_wide(least) || return least * usual
    lo, hi = least, maximum(d) / 0.6744897501960817
    for _ in 1:40
        mid = (lo + hi) / 2
        too_wide(mid) ? (lo = mid) : (hi = mid)
    end
    return (lo + hi) / 2 * usual
end

"""
    _measure_width_rule(widths, errors, set_width; given = false) -> WidthRule

The most common width of the fits that have a precise width within 1.5 times `set_width`, the PSF
width detection was set to, and the spread around it. With `given`, `set_width` is the width of a
single molecule and only the spread is measured.
"""
function _measure_width_rule(widths, errors, set_width; given = false)
    lo, hi = set_width / _WIDTH_WINDOW, set_width * _WIDTH_WINDOW
    use = findall(i -> lo <= widths[i] <= hi && 0 < errors[i] <= _PRECISE_WIDTH * widths[i], eachindex(widths))
    w, e = widths[use], errors[use]
    given && return WidthRule(set_width, _width_spread(w, e, set_width))
    length(use) < _MIN_WIDTH_FITS && return WidthRule(NaN, NaN)
    usual = _half_sample_center(sort(w))
    # Within a tenth of an end of the range, the most common width may well lie outside.
    lo / 0.9 <= usual <= 0.9 * hi || return WidthRule(usual, NaN)
    return WidthRule(usual, _width_spread(w, e, usual))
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

"""
    _width_rules(emitters, set_width; given = false) -> Vector{(; width, error, rules, measured)}

The width rules of a set of fits: one entry per free width, naming the width's field, its error's
field and the `WidthRule` of each dataset by number, since the focus can differ between datasets.
`measured` holds the datasets in which every free width was measured, the only ones filtered: where
the width along x was found and the one along y was not, both let every fit pass.
Empty when the fits have no free width.
"""
function _width_rules(emitters, set_width; given = false)
    members = Dict{Int, Vector{Int}}()
    foreach(i -> push!(get!(members, emitters[i].dataset, Int[]), i), eachindex(emitters))
    fields = map(collect(_width_fields(emitters))) do f
        w = Float64[getproperty(e, f.width) for e in emitters]
        s = Float64[getproperty(e, f.error) for e in emitters]
        (; f.width, f.error, rules = Dict(d => _measure_width_rule(w[m], s[m], Float64(set_width); given) for (d, m) in members))
    end
    measured = Set(d for d in keys(members) if all(f -> _is_measured(f.rules[d]), fields))
    return [(; f..., measured) for f in fields]
end

# How far a width of a fit lies above the usual one of its dataset, in uncertainties.
_width_excess(e, r::NamedTuple) =
    e.dataset in r.measured ? _width_excess(r.rules[e.dataset], getproperty(e, r.width), getproperty(e, r.error)) : -Inf

_passes_width_rules(e, rules) = all(r -> _width_excess(e, r) <= _WIDTH_RULE_LIMIT, rules)

# "129.7 nm", or the range when the datasets differ: "129.4 to 154.1 nm by dataset".
function _usual_width_text(widths)
    all(isnan, widths) && return "not measured"
    lo, hi = extrema(filter(!isnan, widths)) .* 1000
    return hi > 1.02 * lo ? "$(round(lo, digits = 1)) to $(round(hi, digits = 1)) nm by dataset" : "$(round((lo + hi) / 2, digits = 1)) nm"
end
_measured_widths(r) = [_is_measured(x) ? x.usual : NaN for (_, x) in sort!(collect(r.rules); by = first)]

# Why the width could not be measured, naming the datasets; empty when it was in all of them.
function _width_problem(rules, set_width)
    bad = sort!(unique(d for r in rules for (d, x) in r.rules if !_is_measured(x)))
    isempty(bad) && return ""
    nm(x) = round(Int, 1000 * x)
    range = "$(nm(set_width / _WIDTH_WINDOW)) to $(nm(set_width * _WIDTH_WINDOW)) nm, around the $(nm(set_width)) nm that detection was set to (BoxerConfig psf_sigma)"
    ends = [x.usual for r in rules for x in values(r.rules) if !_is_measured(x) && !isnan(x.usual)]
    why = isempty(ends) ? "Fewer than $_MIN_WIDTH_FITS fits have a precise width in the range $range." :
        "The most common width, $(nm(median(ends))) nm, lies at the end of the range $range. Either that setting is wrong, or most fits are not single molecules."
    return "The usual width of a single molecule was not found in $(length(bad)) of $(length(first(rules).rules)) dataset(s) " *
        "($(join(first(bad, 10), ", "))$(length(bad) > 10 ? ", ..." : "")). $why"
end

"""
    _width_warnings(smld, rules, cfg) -> Vector{String}

What the filter says about the rule, in the log and in its stats.md: a given width far from the one
detection was set to, a usual width that was not found, and, whatever the measurement said, a large
share dropped from a dataset or from a tenth of its frames (focus can be lost in part of a movie).
"""
function _width_warnings(smld, rules, cfg)
    out = String[]
    nm(x) = "$(round(Int, 1000 * x)) nm"
    set_width = _set_width(smld)
    if cfg.psf_sigma isa Float64
        set_width === nothing || set_width / _WIDTH_WINDOW <= cfg.psf_sigma <= set_width * _WIDTH_WINDOW || push!(
            out, "The given width, $(nm(cfg.psf_sigma)), is more than $_WIDTH_WINDOW times away from the $(nm(set_width)) that detection was set to. Widths are in microns."
        )
    else
        problem = _width_problem(rules, set_width)
        isempty(problem) || push!(out, "$problem The filter keeps every fit of these datasets; give the width in microns to filter them.")
    end

    # Fits and dropped fits of each dataset, in all frames (0) and in each tenth of them (1 to 10)
    counts = Dict{Int, Matrix{Int}}()
    lengths = get(smld.metadata, "frames_per_dataset", Int[])
    frames(d) = d <= length(lengths) ? lengths[d] : smld.n_frames
    for e in smld.emitters
        c = get!(() -> zeros(Int, 2, 11), counts, e.dataset)
        tenth = clamp(cld(10 * e.frame, frames(e.dataset)), 1, 10)
        c[1, [1, tenth + 1]] .+= 1
        _passes_width_rules(e, rules) || (c[2, [1, tenth + 1]] .+= 1)
    end
    large = String[]
    for d in sort!(collect(keys(counts)))
        share = [n >= (k == 1 ? 0 : _MIN_DROPPED) ? n / max(1, c) : 0.0 for (k, (c, n)) in enumerate(eachcol(counts[d]))]
        k = share[1] > _LARGE_WIDE_SHARE ? 1 : argmax(share)
        share[k] > _LARGE_WIDE_SHARE || continue
        n = frames(d)
        part = k == 1 ? "" : " in its frames $(((k - 2) * n) ÷ 10 + 1) to $(((k - 1) * n) ÷ 10)"
        push!(large, "$(round(Int, 100 * share[k]))% of dataset $d$part (usual width $(join([nm(r.rules[d].usual) for r in rules], " and ")))")
    end
    isempty(large) || push!(
        out, "The filter drops many fits as wider than a single molecule: $(join(first(large, 5), ", "))$(length(large) > 5 ? " and parts of $(length(large) - 5) more datasets" : ""). " *
            "Look at fit_quality.png and the detection overlay. The movie is crowded, shows a bright edge or lost its focus, or the usual width is wrong: molecules at several depths, spots that are on in every frame, or a wrong width setting."
    )
    return out
end

# Whether each fit has no other fit of the same frame and dataset within 8 widths: farther away, a
# neighbor adds no light to a fitting box.
function _isolated(emitters, width)
    distance = 8 * width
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
    _width_stats(smld, frames_per_dataset, set_width) -> WidthStats

Measure `WidthStats` on the raw fits.
"""
function _width_stats(smld::BasicSMLD, frames_per_dataset, set_width)
    emitters = smld.emitters
    (set_width === nothing || isempty(_width_fields(emitters))) && return WidthStats()
    rules = _width_rules(emitters, set_width)
    problem = _width_problem(rules, set_width)
    measured = _measured_widths.(rules)      # by dataset, those without a fit left out
    usual = fill(NaN, length(frames_per_dataset))
    usual[sort!(collect(keys(first(rules).rules)))] = [mean(x) for x in zip(measured...)]      # the mean of the two axes
    all(isnan, usual) && return WidthStats(; set_width, usual_width = usual, problem)
    passes = [_passes_width_rules(e, rules) for e in emitters]

    # Active molecules: fits that look like one, with a precise width, since noise has none.
    relative_error(e) = maximum(getproperty(e, r.error) / getproperty(e, r.width) for r in rules)
    active = findall(i -> passes[i] && relative_error(emitters[i]) <= _PRECISE_WIDTH, eachindex(emitters))
    typical = isempty(active) ? NaN : median(relative_error(emitters[i]) for i in active)
    typical > _UNCERTAIN_WIDTH && isempty(problem) && (
        problem = "The usual width may be too small: the widths it is measured on are typically uncertain by $(round(Int, 100 * typical)) %. " *
            "The molecules are too dim for their background, or the boxes too small, for a precise width; do not set detection to it."
    )
    before = cumsum([0; frames_per_dataset])
    n_frames = before[end]
    tenth = max(1, n_frames ÷ 10)
    xe, ye = smld.camera.pixel_edges_x, smld.camera.pixel_edges_y
    area = (last(xe) - first(xe)) * (last(ye) - first(ye))
    density = map((0, (n_frames - tenth) ÷ 2, n_frames - tenth)) do start
        count(i -> start < before[emitters[i].dataset] + emitters[i].frame <= start + tenth, active) / (area * tenth)
    end

    alone = findall(passes .& _isolated(emitters, median(filter(!isnan, usual))))
    return WidthStats(;
        set_width, usual_width = usual, wide = 1 - mean(passes), density, problem, n_isolated = length(alone),
        isolated_low_pvalue = _has_pvalue(emitters) && !isempty(alone) ? mean(emitters[i].pvalue < 1.0e-3 for i in alone) : NaN
    )
end

# The section "Width and Crowding" of the detection report.
function _write_width_stats(io::IO, s::WidthStats)
    pct(x) = "$(round(100 * x, digits = 1))%"
    println(io, "")
    println(io, "## Width and Crowding")
    if isempty(s.usual_width)
        println(io, "- Not available: the fits have no free width (as GaussianXYNBS has), or detection was not given a PSF width")
        return
    end
    println(io, "- **Usual width of a single molecule**: $(_usual_width_text(s.usual_width)) (detection was set to $(round(1000 * s.set_width, digits = 1)) nm)")
    isempty(s.problem) || println(io, "- **Warning**: $(s.problem)")
    isnan(s.wide) && return
    println(io, "- **Fits wider than a single molecule**: $(pct(s.wide)); `FilterConfig(psf_sigma = :single)` removes them")
    println(io, "- **Active molecules per µm² per frame**: $(join(round.(s.density, sigdigits = 2), ", ")) in the first, middle and last tenth of the frames (fits with the width of one molecule)")
    isnan(s.isolated_low_pvalue) && return
    println(io, "- **p-value below 0.001 among isolated fits of usual width**: $(pct(s.isolated_low_pvalue)) (0.1% for single molecules that the PSF model and the camera calibration describe)")
    # 2 % is a choice: what is worth a remark
    s.n_isolated >= 50 && s.isolated_low_pvalue > 0.02 && println(
        io, "- **A p-value filter would remove these single molecules too**. Causes: neighbors too dim to be detected, " *
            "an uneven background such as the edge of the illuminated area, a PSF that differs from the model, a camera calibration that is off, or motion during a frame."
    )
    return
end

# In info.toml: one key per number, those that could not be measured left out.
function _write_info_field!(io::IO, name::Symbol, s::WidthStats)
    for f in fieldnames(WidthStats)
        v = getfield(s, f)
        (v isa AbstractFloat && isnan(v)) || v == "" || _write_info_field!(io, Symbol(name, "_", f), v isa Vector ? Tuple(v) : v)
    end
    return
end
