using SMLMAnalysis
using Logging
using Random
using Statistics
using Test
using TOML

# Fits that hold two molecules: FilterConfig(psf_sigma = :single) and the crowding section of the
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

# Molecules at random, `density` on per µm² per frame, each on for one frame. Returns the image
# stack and the molecules of each frame. `twice` applies shot noise a second time.
function _movie(density, photons, n_frames; seed = 1, twice = false)
    rng = Xoshiro(seed)
    n = round(Int, density * FIELD^2 * n_frames)
    molecules = [
        SA.Emitter2DFit{Float64}(FIELD * rand(rng), FIELD * rand(rng), photons, 0.0, 0.0, 0.0, 0.0, 0.0; frame = rand(rng, 1:n_frames))
            for _ in 1:n
    ]
    Random.seed!(seed)
    camera = IdealCamera(PIXELS, PIXELS, 0.1)
    (images, _) = SA.gen_images(
        SA.BasicSMLD(molecules, camera, n_frames, 1), SA.MicroscopePSFs.GaussianPSF(WIDTH);
        bg = 5.0, support = 1.0, sampling = 4, poisson_noise = true
    )
    twice && (images = SA.SMLMSim.poisson_noise(images))
    by_frame = [filter(m -> m.frame == f, molecules) for f in 1:n_frames]
    return images, by_frame
end

# Two or more molecules within two widths of the fit, or a fit on none of several nearby.
function _is_fused(fit, by_frame)
    d = [hypot(m.x - fit.x, m.y - fit.y) for m in by_frame[fit.frame]]
    return count(<(2WIDTH), d) > 1 ||
        (count(<(0.6), d) > 1 && minimum(d) > max(0.03, 3sqrt(2) * max(fit.σ_x, fit.σ_y)))
end

function _fit_movie(density, photons, n_frames; model = GaussianXYNBS(), kwargs...)
    images, by_frame = _movie(density, photons, n_frames; kwargs...)
    smld, info = with_logger(NullLogger()) do
        analyze([images], _fitted(photons, model); verbose = 0)
    end
    return smld, info, [_is_fused(e, by_frame) for e in smld.emitters]
end

const CROWDED = _fit_movie(0.3, 1000.0, 150)
const SPARSE = _fit_movie(0.03, 1000.0, 400)

_kept(smld, cfg) = (ids = Set(objectid.(filter_kept(smld, cfg))); [objectid(e) in ids for e in smld.emitters])
filter_kept(smld, cfg) = analyze(smld, cfg; verbose = 0)[1].emitters

@testset "the usual width and its spread are measured on the data" begin
    rng = Xoshiro(3)
    errors = 0.002 .+ 0.004 .* rand(rng, 20_000)
    widths(spread) = 0.13 .+ hypot.(errors, spread) .* randn(rng, 20_000)
    all_isolated = trues(20_000)
    rule = SA._measure_width_rule(widths(0.006), errors, all_isolated)
    @test rule.usual ≈ 0.13 atol = 0.001
    @test rule.spread ≈ 0.006 atol = 0.0008
    @test rule.n_isolated == 20_000
    # Errors that explain the scatter leave the least spread, 2 % of the usual width.
    @test SA._measure_width_rule(widths(0.0), errors, all_isolated).spread ≈ 0.0026 atol = 0.0005
    # A quarter of the fits twice as wide, as pairs are, moves neither.
    mixed = widths(0.006)
    mixed[1:5000] .*= 2
    polluted = SA._measure_width_rule(mixed, errors, all_isolated)
    @test polluted.usual ≈ 0.13 atol = 0.002
    @test polluted.spread ≈ 0.006 atol = 0.0015
    # Twice as many dim fits and fits of noise, with widths of any size and large errors, as a low
    # detection threshold lets through, move neither.
    noise = 0.04 .+ 0.4 .* rand(rng, 40_000)
    noisy = SA._measure_width_rule(vcat(widths(0.006), noise), vcat(errors, 0.05 .+ 0.1 .* rand(rng, 40_000)), trues(60_000))
    @test noisy.usual ≈ 0.13 atol = 0.002
    @test noisy.spread ≈ 0.006 atol = 0.0015
    @test 20_000 <= noisy.n_isolated < 25_000
    # Dim fits only: the 200 most precise are used.
    @test SA._measure_width_rule(widths(0.006), 10 .* errors, all_isolated).n_isolated >= 200
    # Too few isolated fits: all are used. No usable width: no rule.
    @test SA._measure_width_rule(mixed, errors, [i <= 10 for i in 1:20_000]).n_isolated == 0
    @test SA._measure_width_rule([NaN, 0.1, -1.0], [0.01, 0.0, 0.01], trues(3)) === nothing
    # A width without a finite error passes nothing.
    @test SA._width_excess(rule, 0.13, 0.002) < 1 < 3 < SA._width_excess(rule, 0.2, 0.002)
    @test SA._width_excess(rule, 0.13, Inf) == Inf
end

@testset "psf_sigma = :single removes fused fits and keeps the others" begin
    smld, _, fused = CROWDED
    kept = _kept(smld, FilterConfig(psf_sigma = :single))
    @test count(fused) > 300
    @test mean(kept[fused]) < 0.2
    @test mean(kept[.!fused]) > 0.99
    # The p-value and the band around the mode cost more good fits on the same movie.
    @test mean(_kept(smld, FilterConfig(pvalue = (1.0e-3, 1.0)))[.!fused]) < 0.95
    @test mean(_kept(smld, FilterConfig(psf_sigma = :auto))[.!fused]) < mean(kept[.!fused])
    # Off unless asked for.
    @test all(_kept(smld, FilterConfig()))
    @test FilterConfig().psf_sigma === nothing

    # Bright molecules at one per µm² per frame: their widths have errors of 1 %, and few are
    # isolated. A usual width measured on all fits drops a third of the good ones.
    bright, _, bright_fused = _fit_movie(1.0, 3000.0, 60)
    kept = _kept(bright, FilterConfig(psf_sigma = :single))
    @test mean(kept[bright_fused]) < 0.2
    @test mean(kept[.!bright_fused]) > 0.97

    # A model with a width per axis tests both.
    xy, _, xy_fused = _fit_movie(0.3, 1000.0, 100; model = GaussianXYNBSXSY())
    kept = _kept(xy, FilterConfig(psf_sigma = :single))
    @test length(SA._width_rules(xy.emitters)) == 2
    @test mean(kept[xy_fused]) < 0.2
    @test mean(kept[.!xy_fused]) > 0.98
end

@testset ":single without a fitted width says so and keeps every fit" begin
    cfg = FilterConfig(psf_sigma = :single)
    fixed, info, _ = _fit_movie(0.03, 1000.0, 50; model = GaussianXYNB(Float32(WIDTH)))
    out, _ = @test_logs (:warn, r"no effect.*no PSF-width field.*before frame connection") match_mode = :any analyze(fixed, cfg; verbose = 0)
    @test length(out.emitters) == length(fixed.emitters)
    @test isnan(info.info.fused_fits.usual_width)
    # Widths without errors (a file of an older version)
    smld, _, _ = SPARSE
    old = deepcopy(smld)
    foreach(e -> e.σ_σ = 0, old.emitters)
    out, _ = @test_logs (:warn, r":single\) has no effect: no fit has a positive width") match_mode = :any analyze(old, cfg; verbose = 0)
    @test length(out.emitters) == length(old.emitters)
    @test isempty(analyze(SA.BasicSMLD(empty(smld.emitters), smld.camera, 1, 1), cfg; verbose = 0)[1].emitters)
    @test_throws ArgumentError FilterConfig(psf_sigma = :singel)
end

@testset "the filter's figures and reports show what :single removes" begin
    smld, _, _ = CROWDED
    cfg = FilterConfig(psf_sigma = :single)
    kept = _kept(smld, cfg)
    psf = SA._resolve_psf_bounds(smld.emitters, cfg)
    @test [SA._fit_box_color(e, cfg, psf) === :green for e in smld.emitters] == kept
    @test occursin("cyan=wider than a single molecule", SA._fit_overlay_title(cfg, smld.emitters))
    panel = SA._quality_panels(smld.emitters, cfg)[:psf]
    series = only(panel.series)
    @test 3.0 in series.lines
    @test sum(c for (c, x) in zip(series.counts, panel.edges) if x >= 3) == count(!, kept)
    mktempdir() do dir
        analyze(smld, cfg; outdir = dir, step_number = 2, verbose = SA.Verbosity.DETAILED)
        step = joinpath(dir, only(filter(startswith("02"), readdir(dir))))
        @test occursin(r"psf_sigma: :single \(up to the usual width \+ 3 uncertainties; σ: usual 1[23]\d\.\d nm", read(joinpath(step, "stats.md"), String))
        @test occursin("| $(count(kept)) | $(count(!, kept)) |", read(joinpath(step, "detailed_stats.md"), String))
        @test isfile(joinpath(step, "fit_quality.png"))
    end
end

@testset "the detection report on crowding" begin
    smld, info, fused = CROWDED
    s = info.info.fused_fits
    @test 0.8 < s.counted < 0.95
    @test s.density ≈ s.counted * length(smld.emitters) / (FIELD^2 * 150) rtol = 1.0e-6
    @test s.local_density ≈ s.density rtol = 0.15
    @test 1 / 1.5 < s.expected_fused / mean(fused) < 1.5
    @test s.usual_width ≈ WIDTH atol = 0.003
    @test s.wide ≈ 1 - mean(_kept(smld, FilterConfig(psf_sigma = :single)))
    @test length(SA._crowding_warnings(s)) == 2
    @test !SA._pvalue_unusable(s)

    sparse = SPARSE[2].info.fused_fits
    @test isempty(SA._crowding_warnings(sparse))
    @test sparse.isolated_low_pvalue < 0.01
    @test !SA._pvalue_unusable(sparse)
    @test sparse.n_isolated > 500

    # Three false fits per molecule, wide ones in a row as on the edge of the illuminated area and
    # narrow ones with large errors as in noise, do not count as molecules.
    truth = SPARSE[1]
    extra = map(1:(3 * length(truth.emitters))) do i
        f = deepcopy(truth.emitters[mod1(i, length(truth.emitters))])
        f.x, f.y = isodd(i) ? (5.0 + 0.1 * randn(), FIELD * rand()) : (FIELD * rand(), FIELD * rand())
        f.σ, f.σ_σ = isodd(i) ? (0.3, 0.01) : (0.13 * rand(), 0.08)
        f
    end
    cluttered = SA._fused_fit_stats(SA.BasicSMLD(vcat(truth.emitters, extra), truth.camera, 400, 1), 400, WIDTH)
    @test cluttered.density ≈ sparse.density rtol = 0.05
    @test isempty(SA._crowding_warnings(cluttered))

    # Molecules on a tenth of the image: the average density hides the crowding.
    patch = deepcopy(CROWDED[1])
    foreach(e -> (e.dataset = 1), patch.emitters)
    wide_camera = IdealCamera(3PIXELS, 3PIXELS, 0.1)
    shifted = [(f = deepcopy(e); f.x += FIELD; f.y += FIELD; f) for e in patch.emitters]
    p = SA._fused_fit_stats(SA.BasicSMLD(shifted, wide_camera, 150, 1), 150, WIDTH)
    @test p.density ≈ s.density / 9 rtol = 1.0e-6
    @test p.local_density > 5 * p.density

    # Shot noise applied twice: isolated molecules fail the p-value, and the report says so.
    noisy = _fit_movie(0.03, 1000.0, 200; twice = true)[2].info.fused_fits
    @test noisy.isolated_low_pvalue > 0.02
    @test SA._pvalue_unusable(noisy)

    mktempdir() do dir
        images, _ = _movie(0.3, 1000.0, 40)
        @test_logs (:warn, r"Crowded: about \d+% of the fits.*psf_sigma = :single") (:warn, r"Very crowded") match_mode = :any min_level = Logging.Warn analyze(
            [images], _fitted(1000.0, GaussianXYNBS()); outdir = dir, step_number = 1, verbose = SA.Verbosity.STANDARD
        )
        step = joinpath(dir, only(filter(startswith("01"), readdir(dir))))
        report = read(joinpath(step, "stats.md"), String)
        for line in (
                r"## Crowding and Fused Fits", r"Active molecules per µm² per frame\*\*: 0\.\d+ over the image, 0\.\d+ around",
                r"holding two or more molecules\*\*: about \d+\.\d%", r"Usual width of a single molecule\*\*: 1[23]\d",
                r"wider than a single molecule\*\*: \d+\.\d%", r"p-value below 0\.001 among isolated", r"\*\*Warning\*\*: Crowded",
            )
            @test occursin(line, report)
        end
        @test !occursin("Do not filter on the p-value", report)
        @test TOML.parsefile(joinpath(step, "info.toml"))["fused_fits_expected_fused"] > 0.05
    end
    io = IOBuffer()
    SA._write_fused_fit_stats(io, noisy)
    @test occursin("Do not filter on the p-value", String(take!(io)))
end
