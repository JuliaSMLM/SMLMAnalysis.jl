using SMLMAnalysis
using Logging
using Random
using Statistics
using Test

# The intensity filter on photon counts whose true share of doubles is known: two molecules lit in
# the same frame at the same place, seen as one localization with the sum of their photons.
const SA = SMLMAnalysis
const LIT = 1800.0      # photons of a molecule that is lit during a whole frame

# Photon counts, one per molecule and frame, of molecules that SMLMSim switches on and off; on for
# `frames_on` frames on average. Counts below 300 are not localized.
function _blinking_counts(n, frames_on; seed)
    Random.seed!(seed)
    camera = IdealCamera(128, 128, 0.1)
    rate = 50.0                                   # frames per second
    (_, info) = SA.simulate(
        SA.StaticSMLMConfig(density = 10.0, σ_psf = 0.13, nframes = 1000, framerate = rate, ndatasets = 1);
        pattern = SA.Nmer2D(n = 1, d = 0.0), camera,
        molecule = SA.GenericFluor(photons = LIT * rate, k_off = rate / frames_on, k_on = 0.5)
    )
    counts = [Float64(rand(SA.Poisson(e.photons))) for e in info.smld_model.emitters]
    counts = shuffle!(filter(>(300), counts))
    @assert length(counts) >= n
    return counts[1:n]
end

# Localizations with the counts `a`, of which a share `p` holds the counts of a second molecule, `b`.
function _with_doubles(a, b, p; seed)
    rng = Xoshiro(seed)
    double = rand(rng, length(a)) .< p
    emitters = [
        SA.Emitter2DFit{Float64}(12.8 * rand(rng), 12.8 * rand(rng), a[i] + double[i] * b[i], 8.0, 0.005, 0.005, 40.0, 1.0; frame = i)
            for i in eachindex(a)
    ]
    return SA.BasicSMLD(emitters, IdealCamera(128, 128, 0.1), length(a), 1), double
end

const UNIFORM = IntensityFilterConfig(field_mode = :uniform)
function _filter(smld, cfg = UNIFORM; kwargs...)
    log = Test.TestLogger(min_level = Logging.Warn)
    kept, info = with_logger(() -> SA.intensityfilter_step(smld, cfg; verbose = 0, kwargs...), log)
    return kept, info, [r.message for r in log.logs]
end

@testset "no share of doubles from counts the model does not describe" begin
    a, b = _blinking_counts(10_000, 2.5; seed = 1), _blinking_counts(10_000, 2.5; seed = 2)
    # The estimate was below 1e-9 for all of these.
    for p in (0.0, 0.03, 0.1)
        smld, _ = _with_doubles(a, b, p; seed = 3)
        _, info, _ = _filter(smld)
        @test info.p2_estimate === nothing
        @test info.p2_misfit > 5
    end

    # The report and the log say why, and the numbers it is made from are still there.
    smld, _ = _with_doubles(a, b, 0.03; seed = 3)
    mktempdir() do dir
        _, step = with_logger(() -> analyze(smld, UNIFORM; outdir = dir, step_number = 1), NullLogger())
        @test step.info.p2_estimate === nothing
        @test !haskey(step.summary, :p2_estimate) && step.summary[:p2_misfit] > 5
        report = read(joinpath(dir, "01_intensityfilter", "stats.md"), String)
        @test occursin(r"\*\*p₂\*\*: not estimated: the photon counts do not follow the model", report)
        @test !occursin("Estimated doubles", report)
    end
    @test _filter(smld, IntensityFilterConfig(field_mode = :uniform, estimate_p2 = false))[2].p2_misfit === nothing
end

@testset "the share of doubles where the model describes the counts" begin
    # A broad distribution of brightness, SA.Gamma: the model's own.
    rng = Xoshiro(4)
    a, b = (rand(rng, SA.Gamma(8.0, LIT / 8), 20_000) for _ in 1:2)
    for (p, tolerance) in ((0.0, 0.005), (0.03, 0.01), (0.1, 0.015))
        smld, double = _with_doubles(a, b, p; seed = 5)
        _, info, warnings = _filter(smld)
        @test info.p2_misfit < 1.5
        @test info.p2_estimate ≈ mean(double) atol = tolerance
        # More doubles than the percentile allows for: the rate lies among them.
        @test length(warnings) == (p > 0.05 ? 1 : 0)
        @test all(occursin(r"about \d+\.\d% .* choose rate_percentile below 0\.\d+", w) for w in warnings)
    end

    # Too few to tell
    smld, _ = _with_doubles(a[1:4000], b[1:4000], 0.1; seed = 5)
    _, info, _ = _filter(smld)
    @test info.p2_estimate === nothing && info.p2_misfit === nothing
    @test occursin("at least 5000 localizations", SA._no_p2_text(info))
end

@testset "a lower percentile removes the doubles of a crowded movie" begin
    a, b = _blinking_counts(10_000, 2.5; seed = 1), _blinking_counts(10_000, 2.5; seed = 2)
    smld, double = _with_doubles(a, b, 0.1; seed = 3)
    removed(cfg) = (ids = Set(objectid.(_filter(smld, cfg)[1].emitters)); [!(objectid(e) in ids) for e in smld.emitters])
    at95 = removed(UNIFORM)
    at85 = removed(IntensityFilterConfig(field_mode = :uniform, rate_percentile = 0.85))
    # As documented: the 95th percentile lies among 10 % doubles, the 85th does not.
    @test mean(at95[double]) < 0.6
    @test mean(at85[double]) > 0.8
    @test mean(at85[.!double]) < 0.01
end

@testset "the share above the tail threshold is counted, not read from a histogram" begin
    masses(x, τ) = SMLMAnalysis._p2_tail_masses(x, IntensityFilterConfig(p2_tail_threshold = τ))
    x = collect(2001.0:3000.0) ./ 2500
    for τ in (0.9, 1.0, 1.1)
        observed, doubles = masses(x, τ)
        @test observed == count(>=(τ), x) / length(x)
        @test doubles == 1
    end
    # Nothing is that bright: 1.5 % was reported.
    @test masses(x, 1.3) == (0.0, 1.0)
    # Sums of two: 0.5 + 0.5, 0.5 + 1 twice, 1 + 1
    @test masses([1.0, 0.5], 1.2) == (0.0, 0.75)
end
