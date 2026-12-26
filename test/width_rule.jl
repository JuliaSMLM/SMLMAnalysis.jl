using SMLMAnalysis
using Logging
using Random
using Statistics
using Test
using TOML

# Fits that hold two molecules: FilterConfig(psf_sigma = :single) and the section on widths of the
# detection report, on simulated movies whose molecules are known.
const SA = SMLMAnalysis
const WIDTH = 0.13    # µm, the PSF of every movie here
const PIXELS = 100
const FIELD = 0.1 * PIXELS

_fitted(photons, model) = DetectFitConfig(
    camera = IdealCamera(PIXELS, PIXELS, 0.1),
    boxer = BoxerConfig(boxsize = 9, psf_sigma = WIDTH, min_photons = photons / 2, backend = :cpu),
    fitter = GaussMLEConfig(psf_model = model, backend = :cpu)
)

_molecule(x, y, photons, frame) = SA.Emitter2DFit{Float64}(x, y, photons, 0.0, 0.0, 0.0, 0.0, 0.0; frame)

# Molecules at random, `density` on per µm² per frame, each on for one frame, within `radius` of
# the center of the image.
function _spread(density, photons, n_frames; seed = 1, radius = Inf)
    rng = Xoshiro(seed)
    all = [_molecule(FIELD * rand(rng), FIELD * rand(rng), photons, rand(rng, 1:n_frames)) for _ in 1:round(Int, density * FIELD^2 * n_frames)]
    return filter(m -> hypot(m.x - FIELD / 2, m.y - FIELD / 2) < radius, all)
end

# The image stack of the molecules and the molecules of each frame. `background` is a number or a
# map. `twice` applies shot noise a second time.
function _movie(molecules, n_frames; seed = 1, twice = false, background = 5.0, width = WIDTH)
    camera = IdealCamera(PIXELS, PIXELS, 0.1)
    (images, _) = SA.gen_images(
        SA.BasicSMLD(molecules, camera, n_frames, 1), SA.MicroscopePSFs.GaussianPSF(width);
        bg = 0.0, support = 1.2, sampling = 4
    )
    Random.seed!(seed)
    images = SA.SMLMSim.poisson_noise(images .+ background)
    twice && (images = SA.SMLMSim.poisson_noise(images))
    return images, [filter(m -> m.frame == f, molecules) for f in 1:n_frames]
end

# Two or more molecules within two widths of the fit, or a fit on none of several nearby.
function _is_fused(fit, by_frame, width = WIDTH)
    d = [hypot(m.x - fit.x, m.y - fit.y) for m in by_frame[fit.frame]]
    return count(<(2width), d) > 1 ||
        (count(<(0.6), d) > 1 && minimum(d) > max(0.03, 3sqrt(2) * max(fit.σ_x, fit.σ_y)))
end

function _fit_movie(molecules, n_frames; model = GaussianXYNBS(), min_photons = 500.0, width = WIDTH, kwargs...)
    images, by_frame = _movie(molecules, n_frames; width, kwargs...)
    smld, info = with_logger(NullLogger()) do
        analyze([images], _fitted(2 * min_photons, model); verbose = 0)
    end
    return smld, info, [_is_fused(e, by_frame, width) for e in smld.emitters], by_frame
end

const CROWDED = _fit_movie(_spread(0.3, 1000.0, 150), 150)
const SPARSE = _fit_movie(_spread(0.03, 1000.0, 400), 400)

_kept(smld, cfg) = (ids = Set(objectid.(filter_kept(smld, cfg))); [objectid(e) in ids for e in smld.emitters])
filter_kept(smld, cfg) = analyze(smld, cfg; verbose = 0)[1].emitters

const SINGLE = FilterConfig(psf_sigma = :single)
_usual(smld) = [r.usual for (_, r) in sort!(collect(only(SA._width_rules(smld.emitters, WIDTH)).rules); by = first)]
_warnings(f) = (log = Test.TestLogger(min_level = Logging.Warn); with_logger(f, log); [r.message for r in log.logs])

@testset "the usual width and its spread are measured near the width detection was set to" begin
    rng = Xoshiro(3)
    n = 20_000
    errors = 0.002 .+ 0.004 .* rand(rng, n)
    widths(spread) = 0.13 .+ hypot.(errors, spread) .* randn(rng, n)
    rule = SA._measure_width_rule(widths(0.006), errors, WIDTH)
    @test rule.usual ≈ 0.13 atol = 0.002
    @test rule.spread ≈ 0.006 atol = 0.0015
    # Errors that explain the scatter leave the least spread, 2 % of the usual width.
    @test SA._measure_width_rule(widths(0.0), errors, WIDTH).spread ≈ 0.0026 atol = 0.0008
    # The setting only says where to look: 20 % off gives the same width.
    @test all(f -> isapprox(SA._measure_width_rule(widths(0.006), errors, f * WIDTH).usual, 0.13; atol = 0.002), (0.8, 1.2))
    # Ten times as many wide fits, as from an edge fitted in every frame, and three times as many
    # narrow ones, as from bright pixels, lie outside the range and move neither.
    others = vcat(0.25 .+ 0.01 .* randn(rng, 10n), 0.03 .+ 0.005 .* rand(rng, 3n))
    rule = SA._measure_width_rule(vcat(widths(0.006), others), vcat(errors, fill(0.003, 13n)), WIDTH)
    @test rule.usual ≈ 0.13 atol = 0.002
    @test rule.spread ≈ 0.006 atol = 0.0015
    # Twice as many fits of noise, of any width and with large errors, do not count.
    noise = 0.04 .+ 0.4 .* rand(rng, 2n)
    @test SA._measure_width_rule(vcat(widths(0.006), noise), vcat(errors, 0.05 .+ 0.1 .* rand(rng, 2n)), WIDTH).usual ≈ 0.13 atol = 0.002
    # The setting far off, or too few fits: no width, and every fit passes.
    for set in (0.7WIDTH, 1.4WIDTH, 2WIDTH)
        off = SA._measure_width_rule(widths(0.006), errors, set)
        @test !SA._is_measured(off)
        @test SA._width_excess(off, 0.3, 0.001) == -Inf
    end
    @test isnan(SA._measure_width_rule(fill(0.13, 19), fill(0.002, 19), WIDTH).usual)
    @test SA._measure_width_rule(fill(0.13, 20), fill(0.002, 20), WIDTH).usual == 0.13
    # A given width is used as it is.
    @test SA._measure_width_rule(widths(0.006), errors, 0.14; given = true).usual == 0.14
    @test SA._measure_width_rule(Float64[], Float64[], 0.14; given = true).spread ≈ 0.0028
    # A width without a finite error passes nothing.
    @test SA._width_excess(rule, 0.13, 0.002) < 1 < 3 < SA._width_excess(rule, 0.2, 0.002)
    @test SA._width_excess(rule, 0.13, Inf) == Inf
end

@testset "a wide PSF over a high background keeps its good fits" begin
    # The width errors are 12 % of the width. The rule lost 3 and 16 % of the good fits of these movies
    # when it took the error to grow as the square of the width and measured the usual width
    # only on fits whose width is known to 10 %. With either one of the two, it loses 3 % or more of one.
    for seed in 1:2
        smld, _, fused = _fit_movie(_spread(0.05, 1000.0, 150; seed), 150; width = 0.17, background = 120.0, seed)
        @test median(e.σ_σ / e.σ for e in smld.emitters) ≈ 0.12 atol = 0.015
        @test only(_usual(smld)) ≈ 0.17 rtol = 0.04
        @test mean(_kept(smld, SINGLE)[.!fused]) > 0.985
    end
end

@testset "the report says when dim molecules make the usual width too small" begin
    dim, info, _ = _fit_movie(_spread(0.05, 200.0, 150), 150; background = 50.0, min_photons = 75.0)
    @test only(info.info.width_stats.usual_width) < 0.97 * WIDTH
    @test occursin(r"^The usual width may be too small: .* typically uncertain by 1[5-9] %", info.info.width_stats.problem)
    @test isempty(CROWDED[2].info.width_stats.problem) && isempty(SPARSE[2].info.width_stats.problem)
    # The filter still works, and does not repeat it.
    @test !any(occursin("too small", w) for w in _warnings(() -> analyze(dim, SINGLE; verbose = 0)))
end

@testset "psf_sigma = :single removes fused fits and keeps the others" begin
    smld, _, fused = CROWDED
    kept = _kept(smld, SINGLE)
    @test count(fused) > 300
    @test mean(kept[fused]) < 0.2
    @test mean(kept[.!fused]) > 0.99
    # The p-value and the band around the mode cost more good fits on the same movie.
    @test mean(_kept(smld, FilterConfig(pvalue = (1.0e-3, 1.0)))[.!fused]) < 0.95
    @test mean(_kept(smld, FilterConfig(psf_sigma = :auto))[.!fused]) < mean(kept[.!fused])
    # Off unless asked for.
    @test all(_kept(smld, FilterConfig()))
    @test FilterConfig().psf_sigma === nothing

    # Bright molecules at one per µm² per frame: their widths have errors of 1 %.
    bright, _, bright_fused = _fit_movie(_spread(1.0, 3000.0, 60), 60; min_photons = 1500.0)
    kept = _kept(bright, SINGLE)
    @test mean(kept[bright_fused]) < 0.4
    @test mean(kept[.!bright_fused]) > 0.97

    # So crowded that the filter says so. The usual width is right to 10 %.
    @test occursin(r"drops many fits as wider than a single molecule: \d+% of dataset 1", only(_warnings(() -> analyze(bright, SINGLE; verbose = 0))))
    @test only(_usual(bright)) ≈ WIDTH rtol = 0.1
    @test isempty(_warnings(() -> analyze(smld, SINGLE; verbose = 0)))

    # A model with a width per axis tests both.
    xy, _, xy_fused = _fit_movie(_spread(0.3, 1000.0, 100), 100; model = GaussianXYNBSXSY())
    kept = _kept(xy, SINGLE)
    @test length(SA._width_rules(xy.emitters, WIDTH)) == 2
    @test mean(kept[xy_fused]) < 0.2
    @test mean(kept[.!xy_fused]) > 0.97

    # A wide PSF over a high background: the width error is 9 % of the width.
    blurred, _, blurred_fused = _fit_movie(_spread(0.2, 1000.0, 150), 150; width = 0.17, background = 50.0)
    kept = _kept(blurred, SINGLE)
    @test mean(kept[blurred_fused]) < 0.7
    @test mean(kept[.!blurred_fused]) > 0.99
end

@testset ":single measures each dataset on its own" begin
    a, b, c = _spread(0.05, 1000.0, 150), _spread(0.05, 1000.0, 150; seed = 2), _spread(0.005, 1000.0, 150; seed = 3)
    movies = [_movie(a, 150), _movie(b, 150; width = 0.155), _movie(c, 150; width = 0.155)]
    smld, info = analyze(first.(movies), _fitted(1000.0, GaussianXYNBS()); verbose = 0)
    @test _usual(smld) ≈ [0.13, 0.155, 0.155] rtol = 0.03
    @test count(e -> e.dataset == 3, smld.emitters) < 100
    kept = _kept(smld, SINGLE)
    good = [!_is_fused(e, movies[e.dataset][2], (0.13, 0.155, 0.155)[e.dataset]) for e in smld.emitters]
    @test all(d -> mean(kept[good .& [e.dataset == d for e in smld.emitters]]) > 0.98, 1:3)
    @test info.info.width_stats.usual_width == _usual(smld)
    @test occursin(r"^1\d\d\.\d to 1\d\d\.\d nm by dataset$", SA._usual_width_text(_usual(smld)))
    # Ten fits are too few: the filter names the dataset, keeps them, and filters the others.
    few = vcat(filter(e -> e.dataset < 3, smld.emitters), filter(e -> e.dataset == 3, smld.emitters)[1:10])
    few = SA.BasicSMLD(few, smld.camera, 150, 3, smld.metadata)
    @test occursin(r"not found in 1 of 3 dataset\(s\) \(3\)\. Fewer than 20 fits.*keeps every fit", only(_warnings(() -> analyze(few, SINGLE; verbose = 0))))
    kept = _kept(few, SINGLE)
    @test all(kept[(end - 9):end]) && !all(kept)
end

@testset "a dataset without a fit has a place in the widths of the report" begin
    fit(dataset, i) = SA.GaussMLE.Emitter2DFitSigma{Float64}(5.0, 5.0, 1000.0, 5.0, WIDTH, 0.01, 0.01, 0.0, 30.0, 1.0, 0.002, 0.5, i, dataset, 0, i)
    smld = SA.BasicSMLD([fit(2, i) for i in 1:20], IdealCamera(PIXELS, PIXELS, 0.1), 20, 3, Dict{String, Any}())
    @test isequal(SA._width_stats(smld, [20, 20, 20], WIDTH).usual_width, [NaN, WIDTH, NaN])
end

@testset "a dataset with one of its two widths not found is kept whole" begin
    fit(x, y, dataset, i) = SA.GaussMLE.Emitter2DFitSigmaXY{Float64}(
        5.0, 5.0, 1000.0, 5.0, x[1], y[1], 0.01, 0.01, 0.0, 30.0, 1.0, x[2], y[2], 0.5, i, dataset, 0, i
    )
    known, unknown, wide = (0.13, 0.002), (0.13, 1.5 * SA._PRECISE_WIDTH * 0.13), (0.18, 0.002)    # a width and its error
    # 20 molecules and one wide fit in each dataset: 1 lacks the width along y, 2 the one along x, 3 none.
    emitters = [fit(i > 20 && a == known ? wide : a, i > 20 && b == known ? wide : b, d, i) for (d, (a, b)) in enumerate([(known, unknown), (unknown, known), (known, known)]) for i in 1:21]
    smld = SA.BasicSMLD(emitters, IdealCamera(PIXELS, PIXELS, 0.1), 21, 3, Dict{String, Any}(SA._SET_WIDTH_KEY => WIDTH))
    @test occursin(r"not found in 2 of 3 dataset\(s\) \(1, 2\)\..*keeps every fit", only(_warnings(() -> @test _kept(smld, SINGLE) == [trues(62); false])))
    # A given width needs no measurement, so it drops the wide fit of each dataset.
    @test _kept(smld, FilterConfig(psf_sigma = WIDTH)) == repeat([trues(20); false], 3)
end

@testset "the wrong fits do not set the usual width" begin
    # 20 to 30 wide fits of a bright edge in every frame, one or two molecules. The molecules lie at
    # least 1 µm inside it: closer, the uneven background widens the spot of a single one too.
    lit = [5.0 + 95.0 / (1 + exp(hypot(i - 50, j - 50) - 35)) for i in 1:PIXELS, j in 1:PIXELS]
    molecules = _spread(0.07, 1000.0, 150; radius = 2.5)
    smld, _, _, by_frame = _fit_movie(molecules, 150; background = lit, min_photons = 300.0)
    real = [any(m -> hypot(m.x - e.x, m.y - e.y) < 0.05, by_frame[e.frame]) for e in smld.emitters]
    @test count(.!real) > 4 * count(real) > 400
    @test only(_usual(smld)) ≈ WIDTH atol = 0.005
    kept = _kept(smld, SINGLE)
    @test mean(kept[real]) > 0.93     # 1 to 3 % of them are fused
    @test mean(kept[.!real]) < 0.1
    # Most fits are the edge, so the filter drops most, and says so.
    @test occursin(r"drops many fits", only(_warnings(() -> analyze(smld, SINGLE; verbose = 0))))

    # Single bright pixels, as many as a tenth of the molecules. Their width ends at the fit's limit, which has
    # no finite error, so detection removes them.
    images, by_frame = _movie(_spread(0.03, 1000.0, 300), 300)
    rng = Xoshiro(5)
    foreach(f -> images[rand(rng, 6:95), rand(rng, 6:95), f] += 2000, 1:3:300)
    smld, info = analyze([images], _fitted(1000.0, GaussianXYNBS()); verbose = 0)
    fused = [_is_fused(e, by_frame) for e in smld.emitters]
    @test info.info.n_nonfinite > 50
    @test !any(e -> e.σ < 0.07, smld.emitters)
    @test only(_usual(smld)) ≈ WIDTH atol = 0.005
    @test mean(_kept(smld, SINGLE)[.!fused]) > 0.98

    # A tenth of the molecules in focus, the others 600 nm deep, 40 % wider: the most common width
    # lies at the end of the range. The filter keeps every fit and says what to do.
    sharp, blurred = _movie(_spread(0.005, 1000.0, 200), 200; background = 0.0)[1], _movie(_spread(0.045, 1000.0, 200; seed = 2), 200; width = 0.184)[1]
    smld, info = analyze([sharp .+ blurred], _fitted(1000.0, GaussianXYNBS()); verbose = 0)
    said = only(_warnings(() -> @test all(_kept(smld, SINGLE))))
    @test occursin(r"most common width, 1[78]\d nm, lies at the end of the range 87 to 195 nm, around the 130 nm that detection was set to.*keeps every fit.*give the width in microns", said)
    @test occursin("The most common width", info.info.width_stats.problem)
    # A width that is given is used, and the filter says how much goes.
    @test occursin(r"drops many fits.*usual width 130 nm", only(_warnings(() -> @test mean(_kept(smld, FilterConfig(psf_sigma = WIDTH))) < 0.5)))
    @test mean(_kept(smld, FilterConfig(psf_sigma = 0.184))) > 0.9
end

@testset ":single needs a fitted width and the width detection was set to" begin
    fixed, info, _ = _fit_movie(_spread(0.03, 1000.0, 50), 50; model = GaussianXYNB(Float32(WIDTH)))
    out, _ = @test_logs (:warn, r"no effect.*no PSF-width field.*before frame connection") match_mode = :any analyze(fixed, SINGLE; verbose = 0)
    @test length(out.emitters) == length(fixed.emitters)
    @test isempty(info.info.width_stats.usual_width)
    # The setting survives drift correction, saving and loading.
    smld, _, _ = CROWDED
    @test SA._set_width(smld) == WIDTH
    loaded = mktempdir(dir -> (SA.save_smld(joinpath(dir, "a.h5"), smld); SA.load_smld(joinpath(dir, "a.h5"))))
    @test SA._set_width(loaded) == WIDTH
    drifted, _ = with_logger(() -> analyze(smld, DriftConfig(degree = 1); verbose = 0), NullLogger())
    @test SA._set_width(drifted) == WIDTH
    # Without it, a number says the width.
    bare = SA.BasicSMLD(smld.emitters, smld.camera, smld.n_frames, 1, Dict{String, Any}())
    @test_throws r"do not carry it.*Give the width" analyze(bare, SINGLE; verbose = 0)
    @test _kept(bare, FilterConfig(psf_sigma = WIDTH)) != _kept(bare, FilterConfig())
    @test mean(_kept(bare, FilterConfig(psf_sigma = WIDTH)) .== _kept(smld, SINGLE)) > 0.97
    @test isempty(analyze(SA.BasicSMLD(empty(smld.emitters), smld.camera, 1, 1), SINGLE; verbose = 0)[1].emitters)
    foreach(bad -> (@test_throws ArgumentError FilterConfig(psf_sigma = bad)), (:singel, 0, -0.13, Inf, NaN))
    @test FilterConfig(psf_sigma = 0.25f0).psf_sigma === 0.25
    @test FilterConfig(psf_sigma = 1).psf_sigma === 1.0
end

@testset "the filter warns about a part of a movie and about a wrong number, in its report too" begin
    # In focus for 160 frames, then 400 nm out of focus.
    sharp, blurred = _spread(0.08, 1000.0, 160), _spread(0.08, 1000.0, 40; seed = 2)
    images = cat(_movie(sharp, 160)[1], _movie(blurred, 40; width = 0.158)[1]; dims = 3)
    smld, _ = analyze([images], _fitted(1000.0, GaussianXYNBS()); verbose = 0)
    @test mean(_kept(smld, SINGLE)) > 0.75
    said = only(_warnings(() -> analyze(smld, SINGLE; verbose = 0)))
    @test occursin(r"drops many fits.*: \d\d% of dataset 1 in its frames 1[68]1 to (180|200) \(usual width 1[23]\d nm\)", said)
    # Nanometers for microns
    wrong = FilterConfig(psf_sigma = 130)
    @test occursin("130000 nm, is more than 1.5 times away from the 130 nm that detection was set to", only(_warnings(() -> analyze(SPARSE[1], wrong; verbose = 0))))
    @test isempty(_warnings(() -> analyze(SPARSE[1], FilterConfig(psf_sigma = 0.14); verbose = 0)))
    for (movie, cfg, text) in ((smld, SINGLE, "in its frames"), (SPARSE[1], wrong, "Widths are in microns"), (SPARSE[1], SINGLE, nothing)), dir in (mktempdir(),)
        with_logger(() -> analyze(movie, cfg; outdir = dir, step_number = 2, verbose = SA.Verbosity.STANDARD), NullLogger())
        report = read(joinpath(dir, only(filter(startswith("02"), readdir(dir))), "stats.md"), String)
        @test text === nothing ? !occursin("Warning", report) : occursin(Regex("- \\*\\*Warning\\*\\*: .*$text"), report)
    end
end

@testset "the filter's figures and reports show what :single removes" begin
    smld, _, _ = CROWDED
    kept = _kept(smld, SINGLE)
    psf = SA._resolve_psf_bounds(smld.emitters, SINGLE, WIDTH)
    @test [SA._fit_box_color(e, SINGLE, psf) === :green for e in smld.emitters] == kept
    @test occursin("cyan=wider than a single molecule", SA._fit_overlay_title(SINGLE, smld.emitters, WIDTH))
    panel = SA._quality_panels(smld.emitters, SINGLE, WIDTH)[:psf]
    series = only(panel.series)
    @test 3.0 in series.lines
    @test sum(c for (c, x) in zip(series.counts, panel.edges) if x >= 3) == count(!, kept)
    for (cfg, name) in ((SINGLE, ":single"), (FilterConfig(psf_sigma = WIDTH), "0.13")), dir in (mktempdir(),)
        kept = _kept(smld, cfg)
        analyze(smld, cfg; outdir = dir, step_number = 2, verbose = SA.Verbosity.DETAILED)
        step = joinpath(dir, only(filter(startswith("02"), readdir(dir))))
        @test occursin(Regex("psf_sigma: $name \\(up to the usual width \\+ 3 uncertainties; σ: usual 1[23]\\d\\.\\d nm, spread"), read(joinpath(step, "stats.md"), String))
        @test occursin("| $(count(kept)) | $(count(!, kept)) |", read(joinpath(step, "detailed_stats.md"), String))
        @test isfile(joinpath(step, "fit_quality.png"))
    end
end

@testset "the detection report on widths and crowding" begin
    smld, info, _ = CROWDED
    s = info.info.width_stats
    @test s.set_width == WIDTH
    @test only(s.usual_width) ≈ WIDTH atol = 0.003
    @test s.wide ≈ 1 - mean(_kept(smld, SINGLE))
    @test all(d -> 0.2 < d < 0.3, s.density)
    @test isempty(s.problem)

    sparse = SPARSE[2].info.width_stats
    @test all(d -> isapprox(d, 0.03; rtol = 0.25), sparse.density)
    @test sparse.isolated_low_pvalue < 0.01
    @test sparse.n_isolated > 500

    # A movie that starts dense: the report shows the fall, over two datasets counted as one movie.
    rng = Xoshiro(3)
    active(f) = 0.15 * exp(-f / 60) + 0.02
    falling = [_molecule(FIELD * rand(rng), FIELD * rand(rng), 1000.0, f) for f in 1:300 for _ in 1:rand(rng, SA.Poisson(FIELD^2 * active(f)))]
    images, _ = _movie(falling, 300)
    _, info = analyze([images[:, :, 1:150], images[:, :, 151:300]], _fitted(1000.0, GaussianXYNBS()); verbose = 0)
    d = info.info.width_stats.density
    @test collect(d) ≈ [mean(active, f) for f in (1:30, 136:165, 271:300)] rtol = 0.2

    # Wide fits, and fits whose width is known to a quarter only, are not molecules.
    extra = map(1:(2 * length(SPARSE[1].emitters))) do i
        f = deepcopy(SPARSE[1].emitters[mod1(i, length(SPARSE[1].emitters))])
        f.x, f.y = FIELD * rand(rng), FIELD * rand(rng)
        f.σ, f.σ_σ = isodd(i) ? (0.3, 0.01) : (0.13, 0.034)
        f
    end
    cluttered = SA._width_stats(SA.BasicSMLD(vcat(SPARSE[1].emitters, extra), smld.camera, 400, 1), [400], WIDTH)
    @test collect(cluttered.density) ≈ collect(sparse.density) rtol = 0.05

    # Nothing is claimed without a free width, without a setting, without fits, or when the usual
    # width is not found.
    text(s) = sprint(SA._write_width_stats, s)
    fixed = _fit_movie(_spread(0.3, 1000.0, 50), 50; model = GaussianXYNB(Float32(WIDTH)))[2].info.width_stats
    empty_movie = SA.BasicSMLD(empty(smld.emitters), smld.camera, 1, 1)
    for none in (fixed, SA._width_stats(smld, [150], nothing), SA._width_stats(empty_movie, [1], WIDTH))
        @test isempty(none.usual_width) && isnan(none.wide)
        @test occursin("Not available", text(none))
    end
    wrong = SA._width_stats(smld, [150], WIDTH / 2)
    @test isnan(only(wrong.usual_width)) && isnan(wrong.wide) && all(isnan, wrong.density)
    @test occursin(r"not measured.*\n- \*\*Warning\*\*: The usual width of a single molecule was not found in 1 of 1", text(wrong))

    # Shot noise applied twice: isolated molecules fail the p-value, and the report says so.
    noisy = _fit_movie(_spread(0.03, 1000.0, 200), 200; twice = true)[2].info.width_stats
    @test noisy.isolated_low_pvalue > 0.02
    @test occursin("A p-value filter would remove these single molecules too", text(noisy))

    mktempdir() do dir
        images, _ = _movie(_spread(0.3, 1000.0, 40), 40)
        analyze([images], _fitted(1000.0, GaussianXYNBS()); outdir = dir, step_number = 1, verbose = SA.Verbosity.STANDARD)
        step = joinpath(dir, only(filter(startswith("01"), readdir(dir))))
        report = read(joinpath(step, "stats.md"), String)
        for line in (
                "## Width and Crowding", r"Usual width of a single molecule\*\*: 1[23]\d\.\d nm \(detection was set to 130\.0 nm",
                r"wider than a single molecule\*\*: \d+\.\d%", r"Active molecules per µm² per frame\*\*: 0\.\d+, 0\.\d+, 0\.\d+ in", r"p-value below 0\.001 among isolated",
            )
            @test occursin(line, report)
        end
        @test !occursin("A p-value filter would remove", report)
        written = TOML.parsefile(joinpath(step, "info.toml"))
        @test length(written["width_stats_density"]) == 3 && !haskey(written, "width_stats_problem")
    end
end
