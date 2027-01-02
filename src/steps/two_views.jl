# ============================================================
# Two views: two images of each molecule in the same frame, fitted together
# ============================================================

# The pixels of a view on the camera: columns x and rows y. A range that runs backward reads a mirrored image the right way round.
const ViewRegion = @NamedTuple{x::StepRange{Int, Int}, y::StepRange{Int, Int}}

"""
    TwoViewConfig <: AbstractSMLMConfig

Where the two images of each molecule are, for `DetectFitConfig(views = TwoViewConfig(...), psf_file = ...)`: the two
polarizations behind a beam splitter, or two focal planes. View 1 is the reference channel of the PSF, in whose
coordinates the positions come out, and view 2 the other one.

**Both views on one camera**
- `region1`, `region2`: the pixels of each view, such as `(x = 1:256, y = 1:512)`, columns and rows. A range that runs
  backward, `(x = 1:256, y = 512:-1:257)`, turns a mirrored view round, for a PSF that was learned on images turned round
  in the same way.
- `origin`: where the positions of the PSF's registration count from. `:chip`, the default: the corner of the camera, as its
  pixel edges say. `:view`: the first pixel of each region, for a PSF learned on two halves that were cut out first. Needed
  for a range that runs backward.

**A camera for each view**
- `camera2`: the camera of view 2. The step's own camera is that of view 1.
- `paths2`: the files of view 2, one for each file of `path` or `paths`, with the same frames. Images in memory are given as
  a pair, `analyze((images1, images2), config)`. With two cameras, a region is that on its own camera.

**Pairs**
- `pair_distance`: molecules found in both views are taken for one when they lie within this distance after the
  registration, in microns. `nothing` takes twice the `psf_sigma` of detection, and at least 2 pixels.
"""
struct TwoViewConfig <: SMLMCore.AbstractSMLMConfig
    region1::Union{ViewRegion, Nothing}
    region2::Union{ViewRegion, Nothing}
    origin::Symbol
    camera2::Union{SMLMCore.AbstractCamera, Nothing}
    paths2::Union{Vector{String}, Nothing}
    pair_distance::Union{Float64, Nothing}
end

function TwoViewConfig(; region1 = nothing, region2 = nothing, origin::Symbol = :chip, camera2 = nothing, paths2 = nothing, pair_distance = nothing)
    region1, region2 = _view_region(region1, "region1"), _view_region(region2, "region2")
    origin in (:chip, :view) || throw(ArgumentError("TwoViewConfig.origin must be :chip (the corner of the camera) or :view (the first pixel of each region), not :$origin"))
    two_cameras = camera2 !== nothing || paths2 !== nothing
    two_cameras || (region1 !== nothing && region2 !== nothing) || throw(
        ArgumentError("TwoViewConfig: say where the views are, with region1 and region2 on one camera, or with camera2 for a second one")
    )
    two_cameras || !_share_pixels(region1, region2) || throw(ArgumentError("TwoViewConfig: region1 and region2 share pixels of the camera"))
    for (region, name) in ((region1, "region1"), (region2, "region2"))
        origin === :chip && region !== nothing && any(r -> step(r) < 0, region) && throw(
            ArgumentError(
                "TwoViewConfig.$name runs backward, so its positions cannot count from the corner of the camera. Set origin = :view; the registration of " *
                    "the PSF must then count from the first pixel of each region too."
            )
        )
    end
    pair_distance === nothing || (isfinite(pair_distance) && pair_distance > 0) || throw(ArgumentError("TwoViewConfig.pair_distance must be positive (microns), got $pair_distance"))
    paths2 = paths2 isa AbstractString ? [String(paths2)] : paths2 === nothing ? nothing : collect(String, paths2)
    return TwoViewConfig(region1, region2, origin, camera2, paths2, pair_distance === nothing ? nothing : Float64(pair_distance))
end

_view_region(::Nothing, name) = nothing
function _view_region(region, name)
    ok = region isa NamedTuple && issetequal(keys(region), (:x, :y)) && all(r -> r isa OrdinalRange{<:Integer} && !isempty(r) && abs(step(r)) == 1, region)
    ok && all(r -> minimum(r) >= 1, region) ||
        throw(ArgumentError("TwoViewConfig.$name must give pixel columns and rows, such as (x = 1:256, y = 1:512), not $(repr(region))"))
    range(r) = Int(first(r)):Int(step(r)):Int(last(r))
    return ViewRegion((range(region.x), range(region.y)))
end
_share_pixels(a, b) = all(k -> minimum(a[k]) <= maximum(b[k]) && minimum(b[k]) <= maximum(a[k]), (:x, :y))

# ------------------------------------------------------------
# The image and the camera of each view
# ------------------------------------------------------------

_full_region(camera) = ViewRegion((1:1:(length(camera.pixel_edges_x) - 1), 1:1:(length(camera.pixel_edges_y) - 1)))

# The camera of a region: its pixel edges, counted as `origin` says, and its part of every map.
function _view_camera(camera, region, origin::Symbol)
    region === nothing && origin === :chip && return camera
    region = something(region, _full_region(camera))
    full = _full_region(camera)
    all(k -> maximum(region[k]) <= last(full[k]), (:x, :y)) ||
        throw(ArgumentError("TwoViewConfig: the region $(_region_text(region)) reaches beyond the camera's $(last(full.x)) columns and $(last(full.y)) rows"))
    edges(all_edges, r) = origin === :chip ? all_edges[first(r):(last(r) + 1)] : collect(eltype(all_edges), (0:length(r)) .* (all_edges[2] - all_edges[1]))
    x, y = edges(camera.pixel_edges_x, region.x), edges(camera.pixel_edges_y, region.y)
    camera isa SCMOSCamera || return IdealCamera(x, y)
    part(map) = map isa AbstractMatrix ? map[region.y, region.x] : map
    return SCMOSCamera(x, y, part(camera.offset), part(camera.gain), part(camera.readnoise), part(camera.qe))
end
_region_text(r) = "(x = $(_range_text(r.x)), y = $(_range_text(r.y)))"
_range_text(r) = step(r) == 1 ? "$(first(r)):$(last(r))" : string(r)

# Images and camera of both views, from the images of one camera or of two.
function _split_views(cfg::TwoViewConfig, images, camera, images2, camera2)
    images2 === nothing && ((images2, camera2) = (images, camera))
    size(images, 3) == size(images2, 3) || throw(
        ArgumentError("the two views have $(size(images, 3)) and $(size(images2, 3)) frames; frame by frame they must show the same molecules")
    )
    part(stack, region) = region === nothing ? stack : view(stack, region.y, region.x, :)
    camera, camera2 = _view_camera(camera, cfg.region1, cfg.origin), _view_camera(camera2, cfg.region2, cfg.origin)
    return part(images, cfg.region1), camera, part(images2, cfg.region2), camera2
end

# ------------------------------------------------------------
# Detection in both views, and a pair of boxes for each molecule
# ------------------------------------------------------------

_pixel_sizes(camera) = (camera.pixel_edges_x[2] - camera.pixel_edges_x[1], camera.pixel_edges_y[2] - camera.pixel_edges_y[1])

# Where detection found the molecule of each box, in camera microns. A box holds it in its middle pixel, except at the edge of the
# image, where the box was moved inward: there it is the brightest place in the box, taken over 3 x 3 pixels.
function _found_positions(rois::ROIBatch)
    camera, b = rois.camera, rois.roi_size
    last_x, last_y = length(camera.pixel_edges_x) - b, length(camera.pixel_edges_y) - b
    px, py = _pixel_sizes(camera)
    middle = (b + 1) ÷ 2
    return map(eachindex(rois.x_corners)) do k
        cx, cy = rois.x_corners[k], rois.y_corners[k]
        i, j = 1 < cx < last_x && 1 < cy < last_y ? (middle, middle) : _brightest_place(view(rois.data, :, :, k))
        (camera.pixel_edges_x[1] + (cx + j - 1.5) * px, camera.pixel_edges_y[1] + (cy + i - 1.5) * py)
    end
end
function _brightest_place(box)
    best, place = -Inf, (1, 1)
    for j in axes(box, 2), i in axes(box, 1)
        around = view(box, max(i - 1, 1):min(i + 1, size(box, 1)), max(j - 1, 1):min(j + 1, size(box, 2)))
        value = mean(around)
        isfinite(value) && value > best && ((best, place) = (value, (i, j)))
    end
    return place
end

_map(registration, p) = (
    registration[1, 1] * p[1] + registration[1, 2] * p[2] + registration[1, 3],
    registration[2, 1] * p[1] + registration[2, 2] * p[2] + registration[2, 3],
)
function _inverse(r)
    d = r[1, 1] * r[2, 2] - r[1, 2] * r[2, 1]
    a = [r[2, 2] -r[1, 2]; -r[2, 1] r[1, 1]] ./ d
    return hcat(a, -a * [r[1, 3], r[2, 3]])
end

# The pixel (column, row) of a position, and the corner of the box around it, moved inward at the edge of the image as detection does;
# `nothing` for a position outside the image.
function _box_corner(camera, p, b::Int)
    px, py = _pixel_sizes(camera)
    nx, ny = length(camera.pixel_edges_x) - 1, length(camera.pixel_edges_y) - 1
    column, row = floor(Int, (p[1] - camera.pixel_edges_x[1]) / px) + 1, floor(Int, (p[2] - camera.pixel_edges_y[1]) / py) + 1
    1 <= column <= nx && 1 <= row <= ny || return nothing
    return clamp(column - (b - 1) ÷ 2, 1, nx - b + 1), clamp(row - (b - 1) ÷ 2, 1, ny - b + 1)
end

_pair_distance(cfg::TwoViewConfig, boxer, camera) =
    @something(cfg.pair_distance, max(2 * something(boxer.psf_sigma, boxer.sigma_small * _pixel_sizes(camera)[1]), 2 * maximum(_pixel_sizes(camera))))

"""
    _boxes_in_two_views(images1, camera1, images2, camera2, registration, boxer, distance) -> (pair, boxes_info, seen, counts, offsets)

Detect molecules in each view, and cut a box in both for every molecule found in either.

A molecule of view 2 is mapped into view 1. One that lies within `distance` of a molecule found there is the same one. The second
box lies where the registration puts the molecule. Molecules whose place in the other view is outside it are left out and counted.

`pair` holds the two `ROIBatch`es, `seen[k]` is 0 for a molecule found in both views, and 1 or 2 for one found in that view only.
`offsets` are the distances between molecules of both views in the same frame, see [`_lost_registration`](@ref).
"""
function _boxes_in_two_views(images1, camera1, images2, camera2, registration, boxer, distance)
    (rois1, boxes_info) = SMLMBoxer.getboxes(images1, camera1, boxer)
    (rois2, _) = SMLMBoxer.getboxes(images2, camera2, boxer)
    back = _inverse(registration)
    found1, found2 = _found_positions(rois1), [_map(back, p) for p in _found_positions(rois2)]
    in_frame = Dict{Int32, Vector{Int}}()
    foreach(k -> push!(get!(in_frame, rois1.frame_indices[k], Int[]), k), eachindex(found1))

    positions, frames, seen = copy(found1), copy(rois1.frame_indices), fill(1, length(found1))
    offsets = _ViewOffsets()
    for (p, frame) in zip(found2, rois2.frame_indices)
        others = get(in_frame, frame, Int[])
        nearest, least = 0, Inf
        for k in others
            d = (p[1] - found1[k][1], p[2] - found1[k][2])
            hypot(d...) <= _SEARCH_DISTANCE && push!(offsets.found, d)
            hypot(d...) < least && ((nearest, least) = (k, hypot(d...)))
        end
        if least <= distance
            seen[nearest] = 0
        else
            push!(positions, p); push!(frames, frame); push!(seen, 2)
        end
    end
    offsets.n1, offsets.n2 = length(found1), length(found2)

    b = boxer.boxsize
    corners1 = [_box_corner(camera1, p, b) for p in positions]
    corners2 = [_box_corner(camera2, _map(registration, p), b) for p in positions]
    inside = findall(k -> corners1[k] !== nothing && corners2[k] !== nothing, eachindex(positions))
    sort!(inside; by = k -> frames[k], alg = Base.Sort.DEFAULT_STABLE)
    frames = frames[inside]
    pair = (_cut_boxes(images1, camera1, corners1[inside], frames, b), _cut_boxes(images2, camera2, corners2[inside], frames, b))
    seen = seen[inside]
    counts = (n_both = count(==(0), seen), n_view1 = count(==(1), seen), n_view2 = count(==(2), seen), n_outside = length(positions) - length(inside))
    return pair, boxes_info, seen, counts, offsets
end

function _cut_boxes(images, camera, corners, frames, b::Int)
    data = Array{Float32, 3}(undef, b, b, length(corners))
    for (k, (x, y)) in enumerate(corners)
        data[:, :, k] .= view(images, y:(y + b - 1), x:(x + b - 1), frames[k])
    end
    return ROIBatch(data, Int32[c[1] for c in corners], Int32[c[2] for c in corners], frames, camera)
end

# ------------------------------------------------------------
# Is the registration right?
# ------------------------------------------------------------
# The joint fit takes the registration as exact, and a wrong one moves the positions without a sign. Two things show it. A small
# error: molecules found in both views, fitted in each view by itself, do not lie where the registration puts them. An error
# larger than the pair distance: hardly any molecule is found in both views, and the distances between the molecules of both
# views have their peak somewhere else.

# Molecules of each dataset that are fitted once more in each view by itself.
const _CHECKED_PAIRS = 1000
# A distance between the views, rms over the field, that is worth a warning, microns, and how many errors it must be away from 0.
# The first is a choice: with an even split a joint position is wrong by about half of it.
const _WRONG_REGISTRATION = 0.01
const _WRONG_ERRORS = 4
# How far off the other view is looked for, microns.
const _SEARCH_DISTANCE = 3.0
const _MIN_FOUND = 50

# Distances between the molecules of both views in the same frame, view 2 minus view 1, microns in view 1; and how many were found in each.
@kwdef mutable struct _ViewOffsets
    found::Vector{NTuple{2, Float64}} = NTuple{2, Float64}[]
    n1::Int = 0
    n2::Int = 0
end
function Base.append!(a::_ViewOffsets, b::_ViewOffsets)
    length(a.found) < 10^7 || return a      # enough to see any peak
    append!(a.found, b.found)
    a.n1 += b.n1
    a.n2 += b.n2
    return a
end

# Molecules fitted in each view by itself: the place in view 1, how far view 2 lies from where the registration puts it, the
# variance of that in x and y, all in microns, the share of light in view 1, and the dataset.
const _ViewDifference = @NamedTuple{x::Float64, y::Float64, dx::Float64, dy::Float64, vx::Float64, vy::Float64, share::Float64, dataset::Int}

function _view_differences(pair, seen, fitter::GaussMLEConfig, dataset::Int)
    both = findall(==(0), seen)
    isempty(both) && return _ViewDifference[]
    chosen = both[unique(round.(Int, range(1, length(both), length = min(length(both), _CHECKED_PAIRS))))]
    model = fitter.psf_model
    alone = map(1:2) do v
        rois = pair[v]
        part = ROIBatch(rois.data[:, :, chosen], rois.x_corners[chosen], rois.y_corners[chosen], rois.frame_indices[chosen], rois.camera)
        (smld, _) = GaussMLE.fit(part, GaussMLEConfig(; psf_model = model.views[v], fitter.backend, fitter.batch_size, fitter.auto_timeout, fitter.gpu_timeout, fitter.on_wait))
        smld.emitters
    end
    r = model.registration
    good(e) = isfinite(e.σ_x) && isfinite(e.σ_y) && e.σ_x > 0 && e.σ_y > 0 && e.photons > 0
    differences = _ViewDifference[]
    for (a, b) in zip(alone...)
        good(a) && good(b) || continue
        (x, y) = _map(r, (a.x, a.y))
        vx = r[1, 1]^2 * a.σ_x^2 + r[1, 2]^2 * a.σ_y^2 + 2 * r[1, 1] * r[1, 2] * a.σ_xy + b.σ_x^2
        vy = r[2, 1]^2 * a.σ_x^2 + r[2, 2]^2 * a.σ_y^2 + 2 * r[2, 1] * r[2, 2] * a.σ_xy + b.σ_y^2
        push!(differences, (; x = Float64(a.x), y = Float64(a.y), dx = Float64(b.x - x), dy = Float64(b.y - y), vx, vy, share = Float64(a.photons / (a.photons + b.photons)), dataset))
    end
    return differences
end

# A line through `d` with the columns `X`: weighted by the variances `v`, points far from it left out. The coefficients, their
# covariance with the scatter that is there instead of the one `v` says, and how many times that one it is.
function _robust_line(X, d, v)
    weight = 1 ./ sqrt.(v)
    keep = trues(length(d))
    middle = median(d)
    far = abs.(d .- middle) .* weight
    keep .= far .<= 5 * max(1.4826 * median(far), 1)
    coefficients, scatter = zeros(size(X, 2)), 1.0
    for _ in 1:10
        count(keep) > size(X, 2) || break
        A = X[keep, :] .* weight[keep]
        coefficients = A \ (d[keep] .* weight[keep])
        left = (d .- X * coefficients) .* weight
        scatter = max(1.4826 * median(abs.(left[keep])), 0.5)
        again = abs.(left) .<= 4 * scatter
        again == keep && break
        keep = again
    end
    A = X[keep, :] .* weight[keep]
    return coefficients, scatter^2 .* inv(A' * A), scatter
end

"""
    _two_view_info(differences, offsets, counts, model, distance, n_datasets) -> TwoViewInfo

Put together what was found in all datasets, and say what is wrong with the registration.
"""
function _two_view_info(differences, offsets, counts, model, distance, n_datasets)
    n = length(differences)
    tr = model.transmission
    known = (; counts..., n_checked = n, share1 = n == 0 ? NaN : median(d.share for d in differences), share1_psf = Float64(tr[1] / (tr[1] + tr[2])))
    lost = _lost_registration(offsets, distance, model)
    n >= 5 || return TwoViewInfo(; known..., problem = lost)

    full = n >= 20
    x0, y0 = median(d.x for d in differences), median(d.y for d in differences)
    X = full ? hcat(ones(n), [d.x - x0 for d in differences], [d.y - y0 for d in differences]) : ones(n, 1)
    (cx, Vx, sx) = _robust_line(X, [d.dx for d in differences], [d.vx for d in differences])
    (cy, Vy, sy) = _robust_line(X, [d.dy for d in differences], [d.vy for d in differences])
    # The distance that is left, over the molecules, and what the errors of the lines alone would make of it.
    squares = mean(abs2, X * cx) + mean(abs2, X * cy)
    noise = mean(i -> sum(X[i, :]' * (Vx + Vy) * X[i, :]), 1:n)
    mismatch = sqrt(max(squares - noise, 0))
    nm(x) = 1000 * Float64(x)
    scatter = sqrt((sx^2 + sy^2) / 2)
    found = (;
        scatter, shift_nm = (nm(cx[1]), nm(cy[1])), shift_error_nm = (nm(sqrt(Vx[1, 1])), nm(sqrt(Vy[1, 1]))),
        mismatch_nm = nm(mismatch), mismatch_error_nm = nm(sqrt(noise)),
        shift_by_dataset_nm = _shift_by_dataset(differences, n_datasets),
    )
    # Turn and scale against the registration: the lines are in view 2, so its own turn and scale are taken out first.
    if full
        change = [cx[2] cx[3]; cy[2] cy[3]] / Matrix(model.registration[:, 1:2])
        found = (; found..., turn_mrad = nm(change[2, 1] - change[1, 2]) / 2, scale_percent = 50 * (change[1, 1] + change[2, 2]))
    end
    info = TwoViewInfo(; known..., found..., problem = lost)
    isempty(lost) || return info
    # Pairs of different molecules lie anywhere within the pair distance, half of it from each other along each axis (rms).
    apart = scatter * sqrt(median((d.vx + d.vy) / 2 for d in differences))
    problem = scatter >= 3 && apart >= distance / 4 ? "what was taken for one molecule in both views mostly is not: the places in the two views differ by $(_nm(nm(apart))) nm " *
        "(rms along each axis), $(round(scatter, sigdigits = 2)) times what their errors allow. $_REGISTRATION_ADVICE" :
        mismatch >= _WRONG_REGISTRATION && mismatch >= _WRONG_ERRORS * sqrt(noise) ? "the views do not fit together: $(_mismatch_text(info)). $_REGISTRATION_ADVICE" :
        _moved_dataset(info)
    return TwoViewInfo(; (f => getfield(info, f) for f in fieldnames(TwoViewInfo) if f != :problem)..., problem)
end

# The shift of each dataset with at least 20 molecules, nm.
function _shift_by_dataset(differences, n_datasets)
    shifts = fill(NaN, 2, n_datasets)
    for ds in 1:n_datasets
        own = filter(d -> d.dataset == ds, differences)
        length(own) >= 20 || continue
        shifts[:, ds] .= 1000 .* (median(d.dx for d in own), median(d.dy for d in own))
    end
    return shifts
end

# A dataset in which view 2 lies elsewhere than in the others, as when one of two cameras moved.
function _moved_dataset(info::TwoViewInfo)
    shifts = info.shift_by_dataset_nm
    measured = findall(!isnan, shifts[1, :])
    length(measured) >= 2 || return ""
    usual = (median(shifts[1, measured]), median(shifts[2, measured]))
    off = [hypot(shifts[1, d] - usual[1], shifts[2, d] - usual[2]) for d in measured]
    size, k = findmax(off)
    # The error of one dataset's median: the shift of all has that of all molecules together.
    error = 1.25 * hypot(info.shift_error_nm...) * sqrt(length(measured))
    size >= 1000 * _WRONG_REGISTRATION && size >= 5 * error || return ""
    return "view 2 moved against view 1 during the recording: in dataset $(measured[k]) it lies $(_nm(size)) nm from where it is in most of them. One registration " *
        "serves all datasets, so the positions of such a dataset are wrong by a part of this. Fit it by itself, with a registration of its own."
end

"""
    _lost_registration(offsets, distance, model) -> String

Whether the molecules of view 2 lie farther from where the registration puts them than the pair distance: what to say, or "".

The distances between all molecules of view 1 and view 2 in the same frame are spread evenly, except those of a molecule to itself, which
pile up at the error of the registration.
"""
function _lost_registration(offsets::_ViewOffsets, distance, model)
    min(offsets.n1, offsets.n2) >= _MIN_FOUND || return ""
    bin = distance / 4
    half = floor(Int, _SEARCH_DISTANCE / bin)
    counts = zeros(Int, 2 * half + 1, 2 * half + 1)
    for (dx, dy) in offsets.found
        i, j = round(Int, dx / bin) + half + 1, round(Int, dy / bin) + half + 1
        checkbounds(Bool, counts, i, j) && (counts[i, j] += 1)
    end
    # Sums over 5 x 5 bins, about the area in which one molecule is found again.
    inner = 3:(2 * half - 1)
    sums = [sum(view(counts, (i - 2):(i + 2), (j - 2):(j + 2))) for i in inner, j in inner]
    usual = 25 * length(offsets.found) / (pi * (_SEARCH_DISTANCE / bin)^2)
    most, where_ = findmax(sums)
    place = (Tuple(where_) .+ 2 .- half .- 1) .* bin
    near = filter(d -> hypot((d .- place)...) <= 2 * bin, offsets.found)
    isempty(near) || (place = (median(first, near), median(last, near)))
    at_home = count(d -> hypot(d...) <= distance, offsets.found)
    by_chance = length(offsets.found) * (distance / _SEARCH_DISTANCE)^2
    is_peak = most >= usual + 6 * sqrt(usual) + 10
    if is_peak && hypot(place...) > distance
        # To view 2's own directions, in which a shift is added to the registration.
        r = model.registration
        shift = (r[1, 1] * place[1] + r[1, 2] * place[2], r[2, 1] * place[1] + r[2, 2] * place[2])
        um(x) = round(x, digits = 2)
        return "the molecules of view 2 lie $(um(shift[1])) um in x and $(um(shift[2])) um in y from where the registration puts them, to within $(um(bin)) um. $_REGISTRATION_ADVICE"
    end
    at_home > by_chance + 5 * sqrt(by_chance) + 5 && return ""
    return "the views do not show the same molecules where the registration puts them: of $(offsets.n1) molecules found in view 1 and $(offsets.n2) in view 2, " *
        "$at_home lie together, no more than by chance, and none of the shifts up to $(_SEARCH_DISTANCE) um fits better. $_REGISTRATION_ADVICE"
end

const _REGISTRATION_ADVICE = "The fit takes the registration in the PSF as exact, so positions, photons and p-values are wrong. Check that the views are " *
    "the right way round (view 1 is the PSF's reference channel), that region1, region2 and origin (or the cameras) are those the PSF was learned with, and that " *
    "nothing in the light path moved since; if it did, learn the PSF again."

_nm(x) = string(x < 10 ? round(x, digits = 1) : round(Int, x))
function _mismatch_text(info::TwoViewInfo)
    signed(x) = string(x < 0 ? "-" : "", _nm(abs(x)))
    text = "in $(info.n_checked) molecules view 2 lies $(signed(info.shift_nm[1])) +- $(_nm(info.shift_error_nm[1])) nm in x and " *
        "$(signed(info.shift_nm[2])) +- $(_nm(info.shift_error_nm[2])) nm in y from where the registration puts it, in the middle of the field"
    isnan(info.turn_mrad) && return text
    return "$text, and $(_nm(info.mismatch_nm)) nm over the whole field (rms; turned by $(round(info.turn_mrad, sigdigits = 2)) mrad, scaled by $(round(info.scale_percent, sigdigits = 2)) %)"
end

# The report's lines on the two views.
function _write_two_views(io::IO, info::TwoViewInfo)
    println(io, "\n## Two views")
    println(io, "- **Molecules found in both views**: $(info.n_both)")
    println(io, "- **In view 1 only**: $(info.n_view1)")
    println(io, "- **In view 2 only**: $(info.n_view2)")
    println(io, "- **Left out, outside the other view**: $(info.n_outside)")
    println(io, "- **Registration**: $(info.n_checked < 5 ? "not checked, too few molecules found in both views" : _mismatch_text(info))")
    isnan(info.scatter) || println(io, "- **Scatter between the views**: $(round(info.scatter, digits = 2)) times what the stated errors of the positions allow (1 when these are right)")
    isnan(info.share1) || println(io, "- **Share of the light in view 1**: $(round(info.share1, digits = 3)), median; the PSF has $(round(info.share1_psf, digits = 3))")
    isempty(info.problem) || println(io, "- **Problem**: $(info.problem)")
    return
end

# The boxes of view 2 on its images, and how the two views fit together.
function _save_two_view_figures(dir, slices, x, y, frames, boxsize, labels, differences, info::TwoViewInfo)
    isempty(slices) || _save_box_overlay(
        dir, "detection_overlay_view2.png", stack(slices), x, y, frames, boxsize, fill(:yellow, length(x));
        title_prefix = "View 2, Frame", frame_labels = labels
    )
    length(differences) < 5 || save(joinpath(dir, "registration.png"), _registration_figure(differences, info))
    return
end

function _registration_figure(differences, info::TwoViewInfo)
    dx, dy = [1000 * d.dx for d in differences], [1000 * d.dy for d in differences]
    fig = Figure(size = (1150, 560))
    isempty(info.problem) || Label(fig[0, 1:2], "The views do not fit together: see stats.md", color = :red, font = :bold)
    ax = Axis(
        fig[1, 1], title = "Molecules fitted in each view by itself", aspect = DataAspect(), yreversed = true,
        xlabel = "View 2 from where the registration puts it, x (nm)", ylabel = "y (nm)"
    )
    # Wrong pairs lie far out; the axes end at 1.2 times the distance that 98 % keep to.
    reach = max(1.2 * quantile(hypot.(dx, dy), 0.98), 5.0)
    scatter!(ax, dx, dy, markersize = 5, color = (:steelblue, 0.5), label = "one molecule")
    vlines!(ax, [0], color = :black, linewidth = 1)
    hlines!(ax, [0], color = :black, linewidth = 1)
    scatter!(ax, [info.shift_nm[1]], [info.shift_nm[2]], marker = :cross, markersize = 18, color = :red, label = "middle")
    xlims!(ax, -reach, reach)
    ylims!(ax, reach, -reach)
    axislegend(ax, position = :rt)

    # The median over the molecules in each part of the field, as a line that starts there.
    ax = Axis(fig[1, 2], aspect = DataAspect(), yreversed = true, xlabel = "x in view 1 (µm)", ylabel = "y in view 1 (µm)")
    xs, ys = [d.x for d in differences], [d.y for d in differences]
    side = max(maximum(xs) - minimum(xs), maximum(ys) - minimum(ys), eps()) / 6
    parts = Dict{Tuple{Int, Int}, Vector{Int}}()
    foreach(k -> push!(get!(parts, (floor(Int, (xs[k] - minimum(xs)) / side), floor(Int, (ys[k] - minimum(ys)) / side)), Int[]), k), eachindex(xs))
    tiles = [(median(xs[k]), median(ys[k]), median(dx[k]), median(dy[k])) for k in values(parts) if length(k) >= 5]
    scatter!(ax, xs, ys, markersize = 2, color = (:gray, 0.4))
    if !isempty(tiles)
        longest = maximum(t -> hypot(t[3], t[4]), tiles)
        scale = 0.9 * side / max(longest, 20.0)       # microns on the page for a nanometer; short lines where the views fit
        line = [Point2f(p...) for t in tiles for p in ((t[1], t[2]), (t[1] + scale * t[3], t[2] + scale * t[4]), (NaN, NaN))]
        lines!(ax, line, color = :red, linewidth = 2)
        scatter!(ax, [Point2f(t[1], t[2]) for t in tiles], markersize = 7, color = :red)
        ax.title = "Over the field: red lines, the longest is $(_nm(longest)) nm"
    end
    return fig
end
