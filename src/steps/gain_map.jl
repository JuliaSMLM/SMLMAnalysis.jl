# ============================================================
# Does the camera's gain map fit the images, and one gain for all pixels instead of it
# ============================================================

"""
    _uniform_gain(camera) -> camera

The camera with one gain for all pixels in place of its gain map: 1 over the mean of the counts per
electron. A pixel more than a factor of 2 from the median of the live ones does not count in the mean
and is marked dead, with a gain of 0. If it is broken, as the map says, it pulls the positions of
molecules by tens of nanometers when it is taken for one like its neighbors; if the map is wrong there,
leaving out a good pixel costs a little precision. Pixels that are dead in the map stay so.

The offset stays as it is. So does a map of the read noise in counts: in electrons it was made with the
gain map, and is made again with the one gain. A camera without a gain map is returned as it is.
"""
_uniform_gain(camera) = camera
function _uniform_gain(c::SCMOSCamera{T}) where {T}
    c.gain isa AbstractMatrix || return c
    live = map(g -> isfinite(g) && g > 0, c.gain)
    any(live) || throw(ArgumentError("gain = :uniform takes the mean of the camera's gain map, but no pixel of it is above 0 and finite"))
    counts = 1 ./ Float64.(c.gain)
    middle = median(counts[live])
    good = live .& (middle / 2 .<= counts .<= 2 * middle)
    gain = T(1 / mean(counts[good]))
    gains = all(good) ? gain : ifelse.(good, gain, ifelse.(live, zero(T), c.gain))
    readnoise = c.readnoise isa AbstractMatrix ? ifelse.(good, c.readnoise ./ c.gain .* gain, c.readnoise) : c.readnoise
    return SCMOSCamera{T}(c.pixel_edges_x, c.pixel_edges_y, c.offset, gains, readnoise, c.qe)
end

# The check needs no more than this many pixel values: 380 frames of 512 x 512 pixels. The frames are spread over the movie.
const _GAIN_CHECK_VALUES = 10^8
# A verdict needs this many standard errors.
const _GAIN_CHECK_ERRORS = 5
# What a wrong map must add to the differences between neighbors to be worth a warning, as a share of the light. A choice:
# below it the map moves positions by about a nanometer at most, in simulated movies of up to 250 photons of background per pixel.
const _GAIN_CHECK_ADDED = 0.005
# The standard error is measured on the scatter between tiles of the image; so many are the fewest it can be trusted on.
const _GAIN_CHECK_TILES = 16

"""
    _check_gain_map(images, camera) -> GainMapCheck or nothing

Whether the gain map of `camera` explains the differences between neighboring pixels in the mean of `images`.

The fit needs to know how strongly each pixel answers to light. A map taken from the variance of the counts against their mean
says how noisy it is, which is something else when the camera evens out its pixels itself.

Neighbors see nearly the same light, so in the mean of many frames a pixel differs from them mostly by its own gain. With
`u` the share by which a pixel lies above the mean of its eight neighbors when all have one gain, and `v` the same with the
map, the map changes it by `w = u - v`. The slope of `u` against `w` is 1 for a right map and 0 for one that says
nothing about how the pixels answer to light. Below 1/2 the image is rougher with the map than without it, since `sum(v^2) > sum(u^2)`: there the map
does more harm than good.

The images are taken as the fit takes them: it uses the quantum efficiency only to find dead pixels, so a map of it that would
even out the image does not count.

Structure in the image, noise and few frames do not move the slope, because they have nothing to do with the map; they make
it uncertain. `nothing` without a gain map, and where too few pixels hold light.
"""
_check_gain_map(images, camera) = nothing
function _check_gain_map(images::AbstractArray{<:Real, 3}, camera::SCMOSCamera)
    camera.gain isa AbstractMatrix && size(camera.gain) == size(images)[1:2] && !isempty(images) || return nothing
    n_frames = clamp(_GAIN_CHECK_VALUES ÷ length(camera.gain), 1, size(images, 3))
    light = zeros(size(camera.gain))
    for frame in range(1, size(images, 3), length = n_frames)
        light .+= Array(view(images, :, :, round(Int, frame)))
    end
    light .= light ./ n_frames .- camera.offset
    live(x) = isfinite(x) && x > 0
    light[.!(isfinite.(light) .& live.(camera.gain) .& live.(camera.qe) .& isfinite.(camera.readnoise))] .= NaN      # dead pixels
    u, v = _above_neighbors(light), _above_neighbors(light .* camera.gain)

    # Beads, broken pixels and the like are left out by their distance from the middle between a right map and a useless one,
    # which favors neither.
    middle = (u .+ v) ./ 2
    seen = filter(isfinite, middle)
    isempty(seen) && return nothing
    center, width = median(seen), _GAIN_CHECK_WIDTHS * _robust_std(seen)
    used = abs.(middle .- center) .<= width          # false for NaN

    products, squares = (@. ifelse(used, (u - v) * u, 0.0)), (@. ifelse(used, (u - v)^2, 0.0))
    total = sum(squares)
    total > 0 || return nothing
    slope = sum(products) / total
    slope_error = _slope_error(products, squares, used, slope)
    isfinite(slope_error) || return nothing
    return GainMapCheck(;
        n_frames, slope, slope_error, spread = _robust_std(u[used] .- v[used]), one_gain = _robust_std(u[used]), with_map = _robust_std(v[used]),
        added = sqrt(max(total / count(used) * (1 - 2 * slope), 0))
    )
end

# The standard error of `slope = sum(products) / sum(squares)`, from its scatter between parts of the image: square tiles, whole
# columns and whole rows, a few at a time, and of the three the largest. A structure lies in few tiles. Cameras that read out by
# column have a gain for each, and with an upright line in the image a whole column says one thing only.
function _slope_error(products, squares, used, slope)
    height, width = size(products)
    side = max(8, cld(min(height, width), 16))
    across, down = max(4, cld(width, 32)), max(4, cld(height, 32))
    error(part, fewest) = begin
        sums = Dict{Tuple{Int, Int}, NTuple{2, Float64}}()
        for k in findall(used)
            sums[part(k)] = get(sums, part(k), (0.0, 0.0)) .+ (products[k], squares[k])
        end
        n = length(sums)
        n < fewest ? NaN : sqrt(sum(abs2(p - slope * s) for (p, s) in values(sums)) * n / (n - 1)) / sum(last, values(sums))
    end
    return max(
        error(k -> (fld1(k[1], side), fld1(k[2], side)), _GAIN_CHECK_TILES),
        error(k -> (0, fld1(k[2], across)), 2), error(k -> (fld1(k[1], down), 0), 2)
    )
end

# Pixels further out than this many standard deviations are left out.
const _GAIN_CHECK_WIDTHS = 4
_robust_std(v) = (m = median(v); 1.4826 * median(abs.(v .- m)))

# The share by which each inner pixel lies above the mean of its eight neighbors; NaN where one of the nine is dead or the
# neighbors hold no light.
function _above_neighbors(light::AbstractMatrix)
    height, width = size(light)
    above = fill(NaN, max(height - 2, 0), max(width - 2, 0))
    @inbounds for j in 2:(width - 1), i in 2:(height - 1)
        around = (
            light[i - 1, j - 1] + light[i, j - 1] + light[i + 1, j - 1] + light[i - 1, j] +
                light[i + 1, j] + light[i - 1, j + 1] + light[i, j + 1] + light[i + 1, j + 1]
        ) / 8
        around > 0 && (above[i - 1, j - 1] = light[i, j] / around - 1)
    end
    return above
end

_gain_of(camera) = hasproperty(camera, :gain) ? camera.gain : nothing

# Whether the check could tell a map that helps from one that does harm.
_is_settled(c::GainMapCheck) = abs(c.slope - 0.5) > _GAIN_CHECK_ERRORS * c.slope_error
_does_harm(c::GainMapCheck) = _is_settled(c) && c.slope < 0.5 && c.added >= _GAIN_CHECK_ADDED

_percent(x) = "$(round(100 * x, sigdigits = 2)) %"
# What the images say about the map. How rough they are only where the map changes it visibly: structure can outweigh it.
function _gain_check_text(c::GainMapCheck)
    roughness = max(c.with_map, c.one_gain) > 1.05 * min(c.with_map, c.one_gain) ?
        "; neighbors differ by $(_percent(c.with_map)) in that mean with the map, and by $(_percent(c.one_gain)) with one gain for all pixels" : ""
    return "the gain differs between neighboring pixels by $(_percent(c.spread)), and the mean of $(c.n_frames) frames confirms " *
        "$(round(Int, 100 * clamp(c.slope, 0, 1))) % of these differences (a right map: 100 %)$roughness"
end

# What to say about a gain map that does harm.
const _GAIN_ADVICE = "A wrong map moves the positions by the same amount in every frame, which no later step shows or averages out. " *
    "Fit with DetectFitConfig(gain = :uniform), which takes one gain for all pixels."
_gain_map_problem(c::GainMapCheck) = "the camera's gain map does not fit the images: $(_gain_check_text(c)). $_GAIN_ADVICE"
