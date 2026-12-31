using SMLMAnalysis
using Logging
using Random
using Statistics
using Test

# A camera's gain map against the images: detection says when the map does not fit the pixels, and
# `gain = :uniform` takes one gain for all of them.
const SA = SMLMAnalysis
const N = 96
# Counts per electron of each pixel, over their mean: `share` is how far the pixels lie apart.
_counts(rng, share) = max.(1 .+ share .* randn(rng, N, N), 0.2)
_columns(rng, share) = repeat(max.(1 .+ share .* randn(rng, 1, N), 0.2), N, 1)
_sensor(counts) = SCMOSCamera(size(counts, 2), size(counts, 1), 0.1, 1.6; offset = 100.0, gain = 0.5 ./ counts, qe = 0.8)

# What a sensor records: `blinking` molecules in each frame, and `always` at the same places in all.
function _movie(rng, sensor, frames; bg = 20.0, blinking = 3, always = Tuple{Float64, Float64}[], photons = 1000.0)
    molecule(x, y, frame) = SA.Emitter2DFit{Float64}(x, y, photons, 0.0, 0.0, 0.0, 0.0, 0.0; frame)
    place() = 0.5 + 8.6 * rand(rng)
    molecules = [
        [molecule(place(), place(), f) for f in 1:frames for _ in 1:blinking];
        [molecule(x, y, f) for f in 1:frames for (x, y) in always]
    ]
    Random.seed!(rand(rng, UInt32))
    return SA.gen_images(SA.BasicSMLD(molecules, sensor, frames, 1), SA.MicroscopePSFs.GaussianPSF(0.13); bg, support = 0.8, camera_noise = true)[1]
end
_problem(images, camera) = (c = SA._check_gain_map(images, camera); c !== nothing && SA._does_harm(c))

@testset "the check of a gain map" begin
    rng = Xoshiro(1)
    counts = _counts(rng, 0.02)
    right, useless = _sensor(counts), _sensor(_counts(rng, 0.02))
    images = _movie(rng, right, 100)
    c = SA._check_gain_map(images, right)
    @test abs(c.slope - 1) < 4 * c.slope_error && c.slope_error < 0.05
    @test c.with_map < c.one_gain && c.added == 0 && SA._is_settled(c) && !SA._does_harm(c)
    @test c.spread ≈ 0.02 * sqrt(9 / 8) rtol = 0.1
    c = SA._check_gain_map(images, useless)
    @test abs(c.slope) < 4 * c.slope_error && c.with_map > c.one_gain && SA._does_harm(c)
    @test c.added ≈ 0.02 * sqrt(9 / 8) rtol = 0.15
    # A map as wrong as it is right makes the image neither rougher nor flatter: nothing to say.
    @test !_problem(images, _sensor(counts .* _counts(rng, 0.02)))
    # Too small an error to move a position
    @test !_problem(_movie(rng, _sensor(ones(N, N)), 100), _sensor(_counts(rng, 0.003)))
    # Nothing to check, or nothing to check it on
    @test SA._check_gain_map(images, SCMOSCamera(N, N, 0.1, 1.6; offset = 100.0, gain = 0.5)) === nothing
    @test SA._check_gain_map(images, IdealCamera(N, N, 0.1)) === nothing
    @test SA._check_gain_map(images, _sensor(ones(N, N))) === nothing
    @test SA._check_gain_map(fill(100.0, N, N, 5), useless) === nothing
    @test SA._check_gain_map(images[1:20, 1:20, :], _sensor(counts[1:20, 1:20])) === nothing
    @test SA._check_gain_map(images[1:2, 1:2, :], _sensor(counts[1:2, 1:2])) === nothing

    # A camera that evens out its pixels itself: each detects another share of the light, and is multiplied by a factor that
    # makes even light give even counts. Its gain map, variance over mean, holds that factor: right about the noise, and useless
    # for the positions. A quantum efficiency that takes the factor out again changes nothing in the fit, so neither here.
    share = _counts(rng, 0.03)
    raw = SCMOSCamera(N, N, 0.1, 1.6; offset = 100.0, gain = 0.5, qe = 0.8 .* share)
    evened = 100 .+ (_movie(rng, raw, 100) .- 100) ./ share
    @test _problem(evened, SCMOSCamera(N, N, 0.1, 1.6; offset = 100.0, gain = 0.5 .* share, qe = 0.8))
    @test _problem(evened, SCMOSCamera(N, N, 0.1, 1.6; offset = 100.0, gain = 0.5 .* share, qe = 0.8 .* share))
    @test !_problem(_movie(rng, raw, 100), SCMOSCamera(N, N, 0.1, 1.6; offset = 100.0, gain = 0.5 ./ share, qe = 0.8))      # measured under even light

    # Dead pixels and pixels whose counts are far off say nothing
    broken = copy(images)
    broken[10, :, :] .= 65535
    broken[40:43, 40, :] .= NaN
    dead(map) = (map = copy(map); map[10, :] .= 0; map[40:43, 40] .= NaN; map)
    marked(camera) = SCMOSCamera(N, N, 0.1, 1.6; offset = 100.0, gain = dead(camera.gain), qe = 0.8)
    @test SA._check_gain_map(broken, marked(right)).slope ≈ 1 atol = 0.1
    @test _problem(broken, marked(useless)) && !_problem(broken, marked(right))
    hot = copy(images)
    hot[rand(rng, 1:(N^2), 90) .+ (0:(N^2):(99 * N^2))'] .+= 3000
    @test _problem(hot, useless) && !_problem(hot, right)
end

@testset "a right map gives no warning in few frames or over structure" begin
    rng = Xoshiro(2)
    beads = [(0.5 + 8.6 * rand(rng), 0.5 + 8.6 * rand(rng)) for _ in 1:50]
    line = [(2.0 + 0.03 * i, 4.8 + 0.2 * sin(i / 9)) for i in 1:200]
    upright = [(0.8 + 1.23 * (i % 7), 0.9 + 0.0112 * i) for i in 1:700]
    movies = [
        (frames = 1,), (frames = 3,), (frames = 20, bg = 1.0), (frames = 20, bg = 0.0), (frames = 30, always = beads, photons = 5000.0),
        (frames = 30, bg = 5.0, always = line),
    ]
    for movie in movies, _ in 1:5
        counts = _counts(rng, 0.02)
        images = _movie(rng, _sensor(counts), movie.frames; Base.structdiff(movie, NamedTuple{(:frames,)})...)
        @test !_problem(images, _sensor(counts))
    end
    # The same structure does not hide a useless map.
    images = _movie(rng, _sensor(_counts(rng, 0.005)), 30; always = beads, photons = 5000.0)
    @test _problem(images, _sensor(_counts(rng, 0.03)))

    # A gain for each column and upright lines: a whole column is one observation, so there is little to tell the map by. An
    # error taken from square tiles alone is 3 times too small here.
    slopes = map(1:12) do _
        sensor = _sensor(_columns(rng, 0.01))
        c = SA._check_gain_map(_movie(rng, sensor, 20; bg = 5.0, blinking = 0, always = upright, photons = 300.0), sensor)
        (c.slope - 1) / c.slope_error
    end
    @test sqrt(mean(abs2, slopes)) < 1.6
end

@testset "one gain for all pixels" begin
    # Counts per electron as a file holds them, 2 counts of read noise in every pixel. SMLMio has the same tests.
    file_camera(counts) = SCMOSCamera(3, size(counts, 1), 0.1, 2 ./ counts; offset = 100 .+ counts, gain = 1 ./ counts, qe = 0.8)
    # The mean is that of 1.5, 2, 2.5 and 2.4: 10 is too far from the median and marked dead, and 0 is a dead pixel already.
    camera = file_camera([1.5 2.0 2.5; 2.4 10.0 0.0])
    one = SA._uniform_gain(camera)
    good = [1, 2, 3, 5]      # by column
    @test one.gain[good] ≈ fill(1 / 2.1, 4) && one.gain[4] == 0 && one.gain[6] == Inf
    @test one.readnoise[good] ≈ fill(2 / 2.1, 4) && one.readnoise[[4, 6]] == camera.readnoise[[4, 6]]
    @test one.offset == camera.offset && one.qe == camera.qe && one.pixel_edges_x == camera.pixel_edges_x
    # Too low counts, limits of a factor of 2 and a median of the live pixels alone: the mean is that of 2, 2 and 2.4.
    one = SA._uniform_gain(file_camera([2.0 2.0 2.4; 0.9 4.6 0.0; 0.0 0.0 0.0]))
    @test one.gain[1, :] ≈ fill(3 / 6.4, 3) && one.gain[2, 1:2] == [0, 0]
    # Without a dead pixel it is a number, in the camera's number type.
    alive = SA._uniform_gain(SCMOSCamera(2, 2, 0.1f0, 1.6f0; gain = Float32[0.5 0.4; 0.5 0.4]))
    @test alive.gain ≈ 1 / 2.25 && alive.gain isa Float32 && alive.readnoise == 1.6f0
    for camera in (IdealCamera(4, 4, 0.1), SCMOSCamera(4, 4, 0.1, 1.6; gain = 0.5))
        @test SA._uniform_gain(camera) === camera
    end
    # A broken pixel beside a molecule, which gives a third of the counts of the others, as the map says
    rng = Xoshiro(4)
    counts = ones(N, N)
    counts[33, 33] = 0.3
    images = _movie(rng, _sensor(counts), 100; blinking = 0, always = [(3.33, 3.28)])
    boxer, fitter = BoxerConfig(boxsize = 9, psf_sigma = 0.13, min_photons = 400.0, backend = :cpu), GaussMLEConfig(psf_model = GaussianXYNB(0.13f0), backend = :cpu)
    smld, _ = analyze(images, DetectFitConfig(; camera = _sensor(counts), gain = :uniform, boxer, fitter); verbose = Verbosity.SILENT)
    near = [e for e in smld.emitters if hypot(e.x - 3.33, e.y - 3.28) < 0.1]
    @test length(near) == 100 && 1000 * hypot(mean(e.x for e in near) - 3.33, mean(e.y for e in near) - 3.28) < 3      # 10 when it counts like the others
    @test_throws r"no pixel of it is above 0" SA._uniform_gain(SCMOSCamera(2, 2, 0.1, 1.6; gain = zeros(2, 2)))
    @test_throws r"gain must be :map .* or :uniform .* not :mean" DetectFitConfig(gain = :mean)
end

@testset "detection warns of a useless gain map, and does without it" begin
    rng = Xoshiro(3)
    sensor, useless = _sensor(_counts(rng, 0.005)), _sensor(_counts(rng, 0.04))
    places = [(0.9 + 1.1 * i, 0.9 + 1.1 * j) for i in 0:7 for j in 0:7]
    images = _movie(rng, sensor, 60; bg = 100.0, blinking = 0, always = places, photons = 1500.0)
    config(; kwargs...) = DetectFitConfig(;
        boxer = BoxerConfig(boxsize = 9, psf_sigma = 0.13, min_photons = 500.0, backend = :cpu),
        fitter = GaussMLEConfig(psf_model = GaussianXYNB(0.13f0), backend = :cpu), kwargs...
    )
    # How far the mean position of each molecule lies from its place, nm
    function off(smld)
        near(x, y) = [e for e in smld.emitters if hypot(e.x - x, e.y - y) < 0.1]
        return sqrt(mean(1.0e6 * abs2(mean(e.x for e in near(x, y)) - x) for (x, y) in places))
    end
    quiet = (; verbose = Verbosity.SILENT)

    mktempdir() do dir
        out(name) = (; outdir = joinpath(dir, name))
        report(name, file) = read(joinpath(dir, name, "01_detectfit", file), String)
        right, _ = @test_logs min_level = Logging.Warn analyze(images, config(camera = sensor); out("right")...)
        # Two datasets, one map: one warning
        said = r"dataset 1: the camera's gain map does not fit the images: the gain differs between neighboring pixels by 4\.\d %, and the mean of 60 frames confirms \d+ % of these differences \(a right map: 100 %\); neighbors differ by .*gain = :uniform"
        wrong, info = @test_logs (:warn, said) min_level = Logging.Warn analyze([images, images], config(camera = useless); out("map")...)
        uniform, clean = @test_logs min_level = Logging.Warn analyze([images, images], config(camera = useless, gain = :uniform); out("uniform")...)
        @test info.info.gain_check.slope < 0.3 && clean.info.gain_check === nothing
        @test off(wrong) > 2 * off(uniform)
        @test off(uniform) < off(right) + 1
        @test median(e.photons for e in uniform.emitters) ≈ median(e.photons for e in right.emitters) rtol = 0.02

        # The camera of the result is that of the fit, and the reports say so.
        @test uniform.camera.gain ≈ 0.5 rtol = 0.01
        @test occursin(r"- gain map: the gain differs .* \*\*The map does not fit the images\.\*\*", report("map", "stats.md"))
        @test occursin("- gain map: the gain differs", report("right", "stats.md")) && !occursin("does not fit", report("right", "stats.md"))
        @test occursin("- gain: one for all pixels", report("uniform", "stats.md")) && !occursin("gain map", report("uniform", "stats.md"))
        @test occursin("gain = \"map\"", report("map", "config.toml")) && occursin("gain = \"uniform\"", report("uniform", "config.toml"))
        @test occursin(r"\ngain = 0\.(49|50)", report("uniform", "config.toml"))
    end
    # In a pipeline the camera is the pipeline's, and the step's setting counts.
    result, _ = @test_logs min_level = Logging.Warn analyze([images], AnalysisConfig(; camera = useless, steps = [config(gain = :uniform)], quiet...))
    @test result.smld.camera.gain ≈ 0.5 rtol = 0.01
end
