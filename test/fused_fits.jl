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

@testset "the usual width and its spread are measured on the data" begin
    rng = Xoshiro(3)
    n = 20_000
    errors = 0.002 .+ 0.004 .* rand(rng, n)
    widths(spread) = 0.13 .+ hypot.(errors, spread) .* randn(rng, n)
    places = [(rand(rng, 1:20), rand(rng, 1:20)) for _ in 1:n]
    rule = SA._measure_width_rule(widths(0.006), errors, places, trues(n))
    @test rule.usual ≈ 0.13 atol = 0.0015
    @test rule.spread ≈ 0.006 atol = 0.0015
    @test rule.n_fits == 500
    # Errors that explain the scatter leave the least spread, 2 % of the usual width.
    @test SA._measure_width_rule(widths(0.0), errors, places, trues(n)).spread ≈ 0.0026 atol = 0.0008
    # A quarter of the fits twice as wide, as pairs are, moves neither.
    mixed = widths(0.006)
    mixed[1:5000] .*= 2
    polluted = SA._measure_width_rule(mixed, errors, places, trues(n))
    @test polluted.usual ≈ 0.13 atol = 0.002
    @test polluted.spread ≈ 0.006 atol = 0.002
    # Twice as many dim fits and fits of noise, with widths of any size and large errors, as a low
    # detection threshold lets through, move neither.
    noise = 0.04 .+ 0.4 .* rand(rng, 2n)
    noisy = SA._measure_width_rule(vcat(widths(0.006), noise), vcat(errors, 0.05 .+ 0.1 .* rand(rng, 2n)), vcat(places, places, places), trues(3n))
    @test noisy.usual ≈ 0.13 atol = 0.002
    @test noisy.spread ≈ 0.006 atol = 0.002
    # Ten times as many wide fits in a tenth of the places, as from an edge fitted in every frame.
    edge = [(rand(rng, 21:60), 0) for _ in 1:(10n)]
    lit = SA._measure_width_rule(vcat(widths(0.0), 0.25 .+ 0.01 .* randn(rng, 10n)), vcat(errors, fill(0.008, 10n)), vcat(places, edge), trues(11n))
    @test lit.usual ≈ 0.13 atol = 0.002
    # Half of the fits squeezed by a neighbor: the isolated ones are used.
    squeezed = widths(0.0)
    squeezed[1:(n ÷ 2)] .-= 0.02
    @test SA._measure_width_rule(squeezed, errors, places, (1:n) .> n ÷ 2).usual ≈ 0.13 atol = 0.0015
    # A tail of fits a little narrower is no reason to take the tail for the molecules.
    tail = widths(0.0)
    tail[1:(n ÷ 5)] .-= 0.02
    @test SA._measure_width_rule(tail, errors, places, falses(n)).usual ≈ 0.13 atol = 0.002
    # Dim fits only: the 200 most precise are used. No usable width: no rule.
    @test SA._measure_width_rule(widths(0.006), 10 .* errors, places, falses(n)).n_fits >= 200
    @test SA._measure_width_rule([0.13, 0.131], [0.01, 0.01], places, falses(2)).usual ≈ 0.13 atol = 0.002
    @test SA._measure_width_rule([NaN, 0.1, -1.0], [0.01, 0.0, 0.01], places, trues(3)) === nothing
    # A width without a finite error passes nothing.
    @test SA._width_excess(rule, 0.13, 0.002) < 1 < 3 < SA._width_excess(rule, 0.2, 0.002)
    @test SA._width_excess(rule, 0.13, Inf) == Inf
end

@testset "the error of a wide fit is not its own excuse" begin
    # Movies of single molecules of two widths with the same light: the error reported at the
    # larger width, scaled to the smaller one, is at least the error reported there.
    fits(width, background) = _fit_movie(_spread(0.02, 1000.0, 100), 100; width, background)[1].emitters
    for background in (10.0, 50.0)
        narrow, wide = fits(0.13, background), fits(0.17, background)
        reported = median(e.σ_σ for e in narrow)
        scaled = median(SA._single_error(0.13, e.σ, e.σ_σ) for e in wide)
        @test reported < scaled < 1.4 * reported
        @test median(e.σ_σ for e in wide) > 1.7 * reported
    end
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

    # Bright molecules at one per µm² per frame: their widths have errors of 1 %.
    bright, _, bright_fused = _fit_movie(_spread(1.0, 3000.0, 60), 60; min_photons = 1500.0)
    kept = _kept(bright, FilterConfig(psf_sigma = :single))
    @test mean(kept[bright_fused]) < 0.2
    @test mean(kept[.!bright_fused]) > 0.97

    # A model with a width per axis tests both.
    xy, _, xy_fused = _fit_movie(_spread(0.3, 1000.0, 100), 100; model = GaussianXYNBSXSY())
    kept = _kept(xy, FilterConfig(psf_sigma = :single))
    @test length(SA._width_rules(xy.emitters)) == 2
    @test mean(kept[xy_fused]) < 0.2
    @test mean(kept[.!xy_fused]) > 0.97

    # A wide PSF over a high background: the width error is 9 % of the width.
    blurred, _, blurred_fused = _fit_movie(_spread(0.2, 1000.0, 150), 150; width = 0.17, background = 50.0)
    kept = _kept(blurred, FilterConfig(psf_sigma = :single))
    @test mean(kept[blurred_fused]) < 0.7
    @test mean(kept[.!blurred_fused]) > 0.99
end

@testset ":single measures each dataset on its own" begin
    a, b = _spread(0.05, 1000.0, 150), _spread(0.05, 1000.0, 150; seed = 2)
    stacks = [_movie(a, 150)[1], _movie(b, 150; width = 0.155)[1]]
    smld, info = analyze(stacks, _fitted(1000.0, GaussianXYNBS()); verbose = 0)
    rules = only(SA._width_rules(smld.emitters)).rules
    @test rules[1].usual ≈ 0.13 atol = 0.003
    @test rules[2].usual ≈ 0.155 atol = 0.004
    kept = _kept(smld, FilterConfig(psf_sigma = :single))
    @test all(d -> mean(kept[[e.dataset == d for e in smld.emitters]]) > 0.95, 1:2)
    @test info.info.fused_fits.widest_width > 1.15 * info.info.fused_fits.narrowest_width
    @test occursin(r"nm by dataset", SA._usual_width_text(only(SA._width_rules(smld.emitters))))
    io = IOBuffer()
    SA._write_fused_fit_stats(io, info.info.fused_fits)
    @test occursin("over the datasets)", String(take!(io)))
    # Too few fits for a rule of its own: the one of all datasets.
    few = vcat(filter(e -> e.dataset == 1, smld.emitters), filter(e -> e.dataset == 2, smld.emitters)[1:50])
    rules = only(SA._width_rules(few)).rules
    @test rules[2].usual ≈ 0.13 atol = 0.003
    # A dataset of false fits only does not get their width.
    foreach(e -> e.dataset == 2 && (e.σ = 0.25), smld.emitters)
    @test only(SA._width_rules(smld.emitters)).rules[2].usual ≈ 0.13 atol = 0.003
end

@testset "a bright edge of the illuminated area is not the usual width" begin
    # 20 to 30 wide fits of the edge in every frame, one or two molecules. The molecules lie at
    # least 1 µm inside it: closer, the uneven background widens the spot of a single one too.
    lit = [5.0 + 95.0 / (1 + exp(hypot(i - 50, j - 50) - 35)) for i in 1:PIXELS, j in 1:PIXELS]
    molecules = _spread(0.07, 1000.0, 150; radius = 2.5)
    smld, info, _, by_frame = _fit_movie(molecules, 150; background = lit, min_photons = 300.0)
    real = [any(m -> hypot(m.x - e.x, m.y - e.y) < 0.05, by_frame[e.frame]) for e in smld.emitters]
    @test count(.!real) > 5 * count(real) > 500
    kept = _kept(smld, FilterConfig(psf_sigma = :single))
    @test mean(kept[real]) > 0.95
    @test mean(kept[.!real]) < 0.1
    s = info.info.fused_fits
    @test s.usual_width ≈ WIDTH atol = 0.005
    @test s.density ≈ length(molecules) / (FIELD^2 * 150) rtol = 0.15
    @test s.expected_fused < 0.06
end

@testset ":single without a fitted width says so and keeps every fit" begin
    cfg = FilterConfig(psf_sigma = :single)
    fixed, info, _ = _fit_movie(_spread(0.03, 1000.0, 50), 50; model = GaussianXYNB(Float32(WIDTH)))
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
        @test occursin(r"psf_sigma: :single \(up to the usual width \+ 3 uncertainties; σ: usual 1[23]\d\.\d nm, spread", read(joinpath(step, "stats.md"), String))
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
    @test 1 / 1.3 < s.expected_fused / mean(fused) < 1.3
    @test s.usual_width == s.narrowest_width == s.widest_width
    @test s.usual_width ≈ WIDTH atol = 0.003
    @test s.set_width == WIDTH
    @test s.wide ≈ 1 - mean(_kept(smld, FilterConfig(psf_sigma = :single)))
    @test length(SA._crowding_warnings(s)) == 2

    sparse = SPARSE[2].info.fused_fits
    @test isempty(SA._crowding_warnings(sparse))
    @test sparse.isolated_low_pvalue < 0.01
    @test !SA._pvalue_unusable(sparse)
    @test sparse.n_isolated > 500
    @test [length(SA._crowding_warnings(SA.FusedFitStats(expected_fused = x))) for x in (0.03, 0.05, 0.09, 0.11)] == [0, 1, 1, 2]

    # Clusters of ten sites, 0.1 µm wide, each site on in 3 % of the frames: the density over the
    # image is low, but a fifth of the fits is fused.
    rng = Xoshiro(9)
    sites = [(x + 0.05 * randn(rng), y + 0.05 * randn(rng)) for (x, y) in [(0.5 + 9rand(rng), 0.5 + 9rand(rng)) for _ in 1:25] for _ in 1:10]
    clustered = [_molecule(x, y, 1000.0, f) for f in 1:200 for (x, y) in sites if rand(rng) < 0.03]
    _, info, fused = _fit_movie(clustered, 200)
    c = info.info.fused_fits
    @test c.density < 0.1
    @test c.local_density > 3 * c.density
    @test 1 / 1.5 < c.expected_fused / mean(fused) < 1.5
    @test length(SA._crowding_warnings(c)) == 2
    # One molecule that blinks often is not a cluster.
    alone = [_molecule(1.0 + i, 1.0 + j, 1000.0, f) for f in 1:300 for i in 0:8 for j in 0:8 if rand(rng) < 0.05]
    @test _fit_movie(alone, 300)[2].info.fused_fits.expected_fused < 0.005

    # Three false fits per molecule, wide ones in a row and ones with errors of a quarter of the
    # width or more, do not count as molecules.
    truth = SPARSE[1]
    extra = map(1:(3 * length(truth.emitters))) do i
        f = deepcopy(truth.emitters[mod1(i, length(truth.emitters))])
        f.x, f.y = isodd(i) ? (5.0 + 0.1 * randn(rng), FIELD * rand(rng)) : (FIELD * rand(rng), FIELD * rand(rng))
        f.σ, f.σ_σ = isodd(i) ? (0.3, 0.01) : (0.13, 0.034)
        f
    end
    cluttered = SA._fused_fit_stats(SA.BasicSMLD(vcat(truth.emitters, extra), truth.camera, 400, 1), [400], WIDTH)
    @test cluttered.density ≈ sparse.density rtol = 0.05
    @test isempty(SA._crowding_warnings(cluttered))

    # Detection set to half the width of the spots: one warning, and no numbers built on it.
    wrong = SA._fused_fit_stats(CROWDED[1], [150], WIDTH / 2)
    @test isnan(wrong.expected_fused) && isnan(wrong.density) && isnan(wrong.isolated_low_pvalue)
    @test occursin(r"usual fitted width is 1[23]\d nm, but detection was set to 65 nm", only(SA._crowding_warnings(wrong)))
    @test SA._fused_fit_stats(CROWDED[1], [150], nothing).expected_fused ≈ s.expected_fused

    # No free width: nothing is claimed.
    fixed = _fit_movie(_spread(0.3, 1000.0, 50), 50; model = GaussianXYNB(Float32(WIDTH)))[2].info.fused_fits
    @test all(f -> isequal(getfield(fixed, f), getfield(SA.FusedFitStats(), f)), fieldnames(SA.FusedFitStats))
    io = IOBuffer()
    SA._write_fused_fit_stats(io, fixed)
    @test occursin("Not available: the fits have no free width", String(take!(io)))
    @test isnan(SA._fused_fit_stats(SA.BasicSMLD(empty(smld.emitters), smld.camera, 1, 1), [1], WIDTH).usual_width)

    # Shot noise applied twice: isolated molecules fail the p-value, and the report says so.
    noisy = _fit_movie(_spread(0.03, 1000.0, 200), 200; twice = true)[2].info.fused_fits
    @test noisy.isolated_low_pvalue > 0.02
    SA._write_fused_fit_stats(io, noisy)
    @test occursin("A p-value filter would remove these single molecules too", String(take!(io)))

    mktempdir() do dir
        images, _ = _movie(_spread(0.3, 1000.0, 40), 40)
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
        @test !occursin("A p-value filter would remove", report)
        @test TOML.parsefile(joinpath(step, "info.toml"))["fused_fits_expected_fused"] > 0.05
    end
end
