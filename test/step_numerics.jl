using SMLMAnalysis
using SMLMFrameConnection
using SMLMDriftCorrection
using GaussMLE
using Test
using Random
using TOML
using Statistics
using Logging

include("filter_checks.jl")

@testset "Fit overlay follows axial filters and criterion order" begin
    e3 = SMLMAnalysis.Emitter3DFit{Float64}(
        0.8, 0.8, 0.5, 1000.0, 10.0, 0.01, 0.01, 0.04, 30.0, 1.0
    )
    cfg = FilterConfig(z = (-0.2, 0.2), sigma_z = (0.0, 0.03))
    @test SMLMAnalysis._fit_box_color(e3, cfg, nothing) === :blue
    title = SMLMAnalysis._fit_overlay_title(cfg, [e3])
    @test occursin("blue=z not in [", title)
    @test occursin("magenta=σ_z not in [", title)
    cam = IdealCamera(16, 16, 0.1)
    smld = SMLMAnalysis.BasicSMLD([e3], cam, 1, 1, Dict{String, Any}())
    @test isempty(SMLMAnalysis._filter_smld(smld, cfg).emitters)
    e3.z = 0.1
    @test SMLMAnalysis._fit_box_color(e3, cfg, nothing) === :magenta
    @test isempty(SMLMAnalysis._filter_smld(smld, cfg).emitters)
    e3.σ_z = 0.02
    @test SMLMAnalysis._fit_box_color(e3, cfg, nothing) === :green
    @test length(SMLMAnalysis._filter_smld(smld, cfg).emitters) == 1
    # The earlier photons criterion takes precedence over z, which precedes PSF width.
    e3.z = 0.5
    @test SMLMAnalysis._fit_box_color(e3, FilterConfig(photons = (0, 500), z = cfg.z), nothing) === :red
    @test SMLMAnalysis._fit_box_color(e3, cfg, (kind = :iso, lo = 0.1, hi = 0.2)) === :blue

    e2 = SMLMAnalysis.Emitter2DFit{Float64}(0.8, 0.8, 1000.0, 10.0, 0.01, 0.01, 30.0, 1.0)
    @test SMLMAnalysis._fit_box_color(e2, cfg, nothing) === :green
    @test !occursin("blue=", SMLMAnalysis._fit_overlay_title(cfg, [e2]))
    @test !occursin("magenta=", SMLMAnalysis._fit_overlay_title(cfg, [e2]))
    @test !occursin("blue=", SMLMAnalysis._fit_overlay_title(cfg, typeof(e3)[]))
end

@testset "Fit overlay applies an explicit zero lower PSF bound" begin
    # FilterConfig(psf_sigma = (0, 0.2)) rejects σ = 0.3; the overlay must color it cyan.
    cam = IdealCamera(16, 16, 0.1)
    cfg = FilterConfig(psf_sigma = (0, 0.2))
    iso(σ) = GaussMLE.Emitter2DFitSigma{Float64}(
        0.8, 0.8, 1000.0, 5.0, σ, 0.01, 0.01, 0.0, 30.0, 0.5, 0.002, 0.4, 1, 1, 0, 1
    )
    aniso(σx, σy) = GaussMLE.Emitter2DFitSigmaXY{Float64}(
        0.8, 0.8, 1000.0, 5.0, σx, σy, 0.01, 0.01, 0.0, 30.0, 0.5, 0.002, 0.002, 0.4, 1, 1, 0, 1
    )
    for (wide, narrow) in ((iso(0.3), iso(0.13)), (aniso(0.13, 0.3), aniso(0.13, 0.14)))
        emitters = [wide, narrow]
        kept = SMLMAnalysis._filter_smld(SMLMAnalysis.BasicSMLD(emitters, cam, 1, 1, Dict{String, Any}()), cfg).emitters
        @test kept == [narrow]
        bounds = SMLMAnalysis._resolve_psf_bounds(emitters, cfg)
        @test bounds !== nothing
        @test SMLMAnalysis._fit_box_color(wide, cfg, bounds) === :cyan
        @test SMLMAnalysis._fit_box_color(narrow, cfg, bounds) === :green
    end
    # :auto keeps its sentinel: no usable mode (all σ zero) disables the criterion in both.
    zero_σ = [iso(0.0), iso(0.0)]
    @test SMLMAnalysis._resolve_psf_bounds(zero_σ, FilterConfig(psf_sigma = :auto)) === nothing
    @test length(SMLMAnalysis._filter_smld(SMLMAnalysis.BasicSMLD(zero_σ, cam, 1, 1, Dict{String, Any}()), FilterConfig(psf_sigma = :auto)).emitters) == 2
end

@testset "Density auto threshold preserves a sparse uniform population" begin
    Random.seed!(42)
    cam = IdealCamera(100, 100, 0.1)
    # Same pair radius as DensityFilterConfig(): 2 * hypot(hypot(0.1, 0.1), ...).
    radius = 0.4
    n = round(Int, 3.0 * 100 / (π * radius^2))
    emitters = [
        SMLMAnalysis.Emitter2DFit{Float64}(
            10 * rand(), 10 * rand(), 1000.0, 10.0, 0.1, 0.1, 30.0, 1.0
        ) for _ in 1:n
    ]
    counts = [
        count(j -> j != i && hypot(emitters[i].x - emitters[j].x, emitters[i].y - emitters[j].y) < radius, 1:n)
            for i in 1:n
    ]
    mode_count = argmax([count(==(k), counts) for k in 0:maximum(counts)]) - 1
    @test 2 <= mean(counts) <= 4
    smld = SMLMAnalysis.BasicSMLD(emitters, cam, 1, 1, Dict{String, Any}())
    filtered, info = analyze(smld, DensityFilterConfig(); verbose = Verbosity.SILENT)
    @test length(filtered.emitters) / n > 0.9
    @test info.info.threshold <= mode_count
end

@testset "Density auto threshold keeps molecules seen different numbers of times" begin
    rng = MersenneTwister(8)
    σ = 0.01
    L = 10.0
    cam = IdealCamera(100, 100, 0.1)
    at(x, y) = SMLMAnalysis.Emitter2DFit{Float64}(x, y, 1000.0, 10.0, σ, σ, 30.0, 1.0)
    # Molecules at `places`, each localized 1, 2, 3, ... times with a mean of `seen`, and false localizations at random
    function sample(places, seen, false_share, width = L)
        real_ = [at(x + σ * randn(rng), y + σ * randn(rng)) for (x, y) in places for _ in 1:(1 + floor(Int, (seen - 0.5) * randexp(rng)))]
        false_ = [at(width * rand(rng), L * rand(rng)) for _ in 1:round(Int, false_share / (1 - false_share) * length(real_))]
        smld = SMLMAnalysis.BasicSMLD([real_; false_], cam, 1, 1, Dict{String, Any}())
        kept, info = analyze(smld, DensityFilterConfig(); verbose = Verbosity.SILENT)
        ids = Set((e.x, e.y) for e in kept.emitters)
        left(v) = isempty(v) ? 0.0 : count(e -> (e.x, e.y) in ids, v) / length(v)
        return left(real_), left(false_), info.info.threshold
    end
    even(density, width = L) = [(width * rand(rng), L * rand(rng)) for _ in 1:round(Int, density * width * L)]
    clusters = [(x + 0.05 * randn(rng), y + 0.05 * randn(rng)) for (x, y) in even(0.3) for _ in 1:12]
    # The valley of the histogram, the rule before, kept 5 % of the molecules in the first case and 3 % in the third.
    for (places, false_share) in ((even(1.0), 0.0), (even(3.0), 0.2), (clusters, 0.0), (clusters, 0.2))
        molecules, false_ones, limit = sample(places, 10, false_share)
        @test molecules > 0.96
        @test false_ones < 0.15
        @test limit >= 1
    end
    # A cell on a part of the field, with the false localizations on it too
    molecules, false_ones, _ = sample(even(3.0, 4.0), 10, 0.2, 4.0)
    @test molecules > 0.96
    @test false_ones < 0.3
    # Molecules seen once, spread evenly, look the same as false localizations: keep all, and say so
    single = SMLMAnalysis.BasicSMLD([at(L * rand(rng), L * rand(rng)) for _ in 1:20_000], cam, 1, 1, Dict{String, Any}())
    kept, info = @test_logs (:warn, r"cannot be told from molecules; keeping all") match_mode = :any analyze(single, DensityFilterConfig(); verbose = Verbosity.SILENT)
    @test length(kept.emitters) == 20_000 && info.info.threshold == 0
    # The report says what it assumed; the same data give the same limit
    smld = SMLMAnalysis.BasicSMLD([at(x + σ * randn(rng), y + σ * randn(rng)) for (x, y) in even(1.0) for _ in 1:5], cam, 1, 1, Dict{String, Any}())
    mktempdir() do dir
        a = analyze(smld, DensityFilterConfig(); outdir = dir, step_number = 1)[2].info.threshold
        @test a == analyze(smld, DensityFilterConfig(); verbose = Verbosity.SILENT)[2].info.threshold
        @test occursin(r"- \*\*False localizations\*\*: at most \d+\.\d% of the input", read(joinpath(dir, "01_densityfilter", "stats.md"), String))
        @test isfile(joinpath(dir, "01_densityfilter", "neighbor_histogram.png"))
    end
end

@testset "Filter diagnostics without p-values" begin
    # DEBUG writes every file STANDARD writes and the detailed stats; the STANDARD run is in
    # long/step_numerics.jl.
    _check_filter_diagnostics_without_pvalues(Verbosity.DEBUG)
    cam = IdealCamera(16, 16, 0.1)
    for E in (SMLMAnalysis.Emitter2DFit{Float64}, SMLMAnalysis.Emitter3DFit{Float64})
        # Empty vectors must also pass every writer without inspecting emitters[1].
        empty_smld = SMLMAnalysis.BasicSMLD(E[], cam, 12, 1, Dict{String, Any}())
        mktempdir() do outdir
            filtered, _ = analyze(
                empty_smld, FilterConfig(pvalue = (0.001, 1.0));
                outdir = outdir, verbose = Verbosity.DEBUG, checkpoint = Checkpoint.NONE
            )
            @test isempty(filtered.emitters)
        end
    end
end

@testset "Bleaching fit degeneracy guard" begin
    Random.seed!(42)

    # Flat data: constant ~30 locs/frame with Poisson-like noise, 19k frames.
    # A flat count series like this drove the unbounded NelderMead fit to a large negative
    # amplitude with k≈0.
    # Expected: reject as degenerate, return nothing.
    flat = [max(0, round(Int, 30 + randn() * sqrt(30))) for _ in 1:19_000]
    @test SMLMAnalysis._estimate_bleaching_rate(flat) === nothing

    # Pure exponential decay: should recover parameters accurately (non-regression).
    t_exp = 1:5000
    exp_data = [max(0, round(Int, 10 + 50 * exp(-0.0005 * i) + randn() * 2)) for i in t_exp]
    res_exp = SMLMAnalysis._estimate_bleaching_rate(exp_data)
    @test res_exp !== nothing
    @test isapprox(res_exp.k_bleach, 5.0e-4, rtol = 0.1)
    @test isapprox(res_exp.offset, 10.0, atol = 2.0)
    @test isapprox(res_exp.N_0, 50.0, atol = 3.0)
    @test res_exp.r_squared > 0.9

    # Bleach-then-flat (realistic DNA-PAINT): should still fit with physical params.
    t_bf = 1:10_000
    bf_data = [max(0, round(Int, 20 + 30 * exp(-0.001 * i) + randn() * 1.5)) for i in t_bf]
    res_bf = SMLMAnalysis._estimate_bleaching_rate(bf_data)
    @test res_bf !== nothing
    @test res_bf.offset >= 0     # physical bound held
    @test res_bf.N_0 >= 0        # physical bound held
    @test res_bf.k_bleach > 0
end

@testset "Driftcorrect max drift: reference frame by dataset_mode" begin
    # (a) Dataset 2 sits 5 um off (inter shift) with a P1 intra term from -0.1 to +0.1 um.
    # :registered measures from dataset 2's own first frame, so the 5 um shift cancels and
    # the excursion is 200 nm. _calc_inter_shifts reports the shift separately.
    m = SMLMDriftCorrection.LegendrePolynomial(2, 2, 100; degree = 1)
    m.inter[2].dm[1] = 5.0
    m.intra[2].dm[1].coefficients = [0.1]
    @test SMLMAnalysis._calc_max_drift(m, :registered) ≈ 200.0 atol = 1.0e-6
    @test SMLMAnalysis._calc_inter_shifts(m)[2] ≈ 5000.0 atol = 1.0e-6

    # (b) Two chunks chained as one acquisition: chunk 1 runs 0 to 0.2 um and chunk 2 runs
    # 0.2 to 0.4 um. :continuous measures from the acquisition's first frame, so the whole
    # 400 nm is drift. :registered measures each chunk from its own first frame, so it
    # sees two 200 nm excursions and the 0.2 um step between them is excluded.
    mc = SMLMDriftCorrection.LegendrePolynomial(2, 2, 100; degree = 1)
    mc.inter[1].dm[1] = 0.1
    mc.intra[1].dm[1].coefficients = [0.1]
    mc.inter[2].dm[1] = 0.3
    mc.intra[2].dm[1].coefficients = [0.1]
    @test SMLMAnalysis._calc_max_drift(mc, :continuous) ≈ 400.0 atol = 1.0e-6
    @test SMLMAnalysis._calc_max_drift(mc, :registered) ≈ 200.0 atol = 1.0e-6
    # The same two entries as chunks of ONE registered dataset: the step between them is drift.
    @test SMLMAnalysis._calc_max_drift(mc, :registered; n_datasets = 1) ≈ 400.0 atol = 1.0e-6

    # Two registered datasets of two chunks each, the second 5 um off: the drift runs over the
    # chunks of a dataset (400 nm), and the offset between the datasets stays out of it.
    mr = SMLMDriftCorrection.LegendrePolynomial(2, 4, 100; degree = 1)
    for (entry, at) in enumerate((0.1, 0.3, 5.1, 5.3))
        mr.inter[entry].dm[1] = at
        mr.intra[entry].dm[1].coefficients = [0.1]
    end
    @test SMLMAnalysis._calc_max_drift(mr, :registered; n_datasets = 2) ≈ 400.0 atol = 1.0e-6
    mktempdir() do dir
        shifts = SMLMAnalysis._calc_inter_shifts(mr)
        SMLMAnalysis._save_drift_detailed(dir, mr, 200, shifts, :registered; n_datasets = 2)
        table = read(joinpath(dir, "per_dataset.md"), String)
        @test occursin("Per-Chunk", table)
        @test occursin("| 4 | 400.0 | 0.0 |", table)
    end

    # (c) One dataset whose trajectory starts at zero: both modes give the old
    # drift_trajectory excursion (max |x| over the trajectory).
    m1 = SMLMDriftCorrection.LegendrePolynomial(2, 1, 100; degree = 1)
    m1.inter[1].dm[1] = 0.1
    m1.intra[1].dm[1].coefficients = [0.1]
    old = maximum(abs.(SMLMDriftCorrection.drift_trajectory(m1; dataset = 1).x)) * 1000
    @test old ≈ 200.0 atol = 1.0e-6
    @test SMLMAnalysis._calc_max_drift(m1, :continuous) ≈ old atol = 1.0e-6
    @test SMLMAnalysis._calc_max_drift(m1, :registered) ≈ old atol = 1.0e-6
end

@testset "Driftcorrect stats.md reports the entropy decrease, not a percent" begin
    # An entropy that starts at zero and ends below it: a percent change would divide by
    # zero, and its sign would flip with the entropy's. The decrease is first minus last.
    m = SMLMDriftCorrection.LegendrePolynomial(2, 1, 100; degree = 1)
    cfg = DriftConfig(quality = :iterative)
    info = (history = [0.0, -0.5, -2.0], entropy = -2.0)
    mktempdir() do dir
        SMLMAnalysis._write_drift_stats(dir, cfg, m, 1.0, 10.0, [0.0], 100, true, 3, info)
        txt = read(joinpath(dir, "stats.md"), String)
        @test occursin("## Entropy History", txt)
        @test occursin("- **Decrease**: 2.0\n", txt)
        @test !occursin("Improvement", txt)
        @test !occursin("%", split(txt, "## Entropy History")[2])
    end
end

@testset "Bleaching fit gives a fast decay its half-life" begin
    # A fit to the smoothed counts made these 2.9, 1.6 and 1.2 times too long, with R² above 0.9.
    rng = MersenneTwister(4)
    for half_life in (10, 25, 50, 200), n in (500, 2000)
        fits = [SMLMAnalysis._estimate_bleaching_rate([rand(rng, SMLMAnalysis.Poisson(5 + 100 * 2.0^(-t / half_life))) for t in 1:n]) for _ in 1:12]
        @test all(!isnothing, fits)
        @test median(f.half_life for f in fits) ≈ half_life rtol = 0.1
        @test all(f -> f.r_squared > 0.9, fits)
    end
end

@testset "Bleaching fit reports no half-life without a decay" begin
    rng = MersenneTwister(5)
    half_lives(movies) = count(!isnothing, SMLMAnalysis._estimate_bleaching_rate.(movies))
    # Constant counts, of molecules that are on for one frame and for five in a row, which scatter more: 6 to 13 of 100 got a half-life.
    for level in (1, 20, 500)
        @test half_lives([[rand(rng, SMLMAnalysis.Poisson(level)) for _ in 1:500] for _ in 1:100]) <= 1
    end
    five(level) = (starts = [rand(rng, SMLMAnalysis.Poisson(level / 5)) for _ in 1:504]; [sum(view(starts, t:(t + 4))) for t in 1:500])
    @test half_lives([five(20) for _ in 1:100]) <= 3
    # One bright frame does not tell a rate: "0.0 frames" was reported.
    @test half_lives([[300; [rand(rng, SMLMAnalysis.Poisson(2)) for _ in 1:499]] for _ in 1:20]) == 0
end

@testset "the residual figure has every dataset" begin
    # Rounding left the last of 8, 15, 24, … datasets out, and above 40 neighbors shared a value.
    for n in (2, 8, 15, 24, 40, 41, 100)
        dataset = repeat(1:n; inner = 3)
        @test SMLMAnalysis._mean_by_dataset(dataset, [d == n ? 100.0 : 0.0 for d in dataset]) == (1:n, [zeros(n - 1); 100.0])
    end
    @test SMLMAnalysis._mean_by_dataset([5, 2, 5], [1.0, 7.0, 3.0]) == ([2, 5], [7.0, 2.0])
    @test last(SMLMAnalysis._bin_residuals(repeat(1.0:8.0; inner = 200), repeat([zeros(7); 100.0]; inner = 200); nbins = 8)[3]) == 100.0
end

@testset "the shift figure's lines hold the shifts of a movie that bleaches" begin
    # Without motion 95 % of the shifts lie within 2 σ, also at the end, where few molecules are left. A single σ for the whole movie held 80 %.
    rng = MersenneTwister(6)
    σ, id = 0.01, 0
    emitters = SMLMAnalysis.Emitter2DFit{Float64}[]
    for t in 1:1500, _ in 1:rand(rng, SMLMAnalysis.Poisson(3 + 20 * 2.0^(-t / 500)))
        id += 1
        append!(emitters, [SMLMAnalysis.Emitter2DFit{Float64}(1 + σ * randn(rng), 1 + 2σ * randn(rng), 1000.0, 5.0, σ, 2σ, 10.0, 1.0; frame = t + k, dataset = 2, track_id = id) for k in 0:1])
    end
    smld = SMLMAnalysis.BasicSMLD(emitters, IdealCamera(32, 32, 0.1), 1501, 2, Dict{String, Any}())
    shifts = SMLMAnalysis._linked_shifts(smld)
    @test collect(keys(shifts)) == [2]
    d = shifts[2]
    @test first(d.gframes) == 1502
    inside(x, σ, part, k = 1.0) = mean(abs.(x[part]) .<= SMLMAnalysis._shift_limit(σ, k)[part])
    for part in (1:375, 1125:length(d.dx)), (x, s) in ((d.dx, d.σ_dx), (d.dy, d.σ_dy))
        @test 0.91 < inside(x, s, part) < 0.985
    end
    # Fits whose uncertainties are half the true ones: the calibration's scale makes up for it.
    @test inside(d.dx, d.σ_dx ./ 2, 1:375) < 0.8 && inside(d.dx, d.σ_dx ./ 2, 1:375, 2.0) == inside(d.dx, d.σ_dx, 1:375)
end

@testset "Bleaching fit counts frames without a localization" begin
    # Poisson counts from 2*exp(-t/2000) with no offset: most frames hold no localization.
    # Leaving the empty frames out gave an offset near 1 and an amplitude near 1.2.
    rng = MersenneTwister(1)
    k = 1 / 2000
    counts = [rand(rng, SMLMAnalysis.Poisson(2 * exp(-k * t))) for t in 1:10_000]
    res = SMLMAnalysis._estimate_bleaching_rate(counts)
    @test res !== nothing
    @test res.offset < 0.1
    @test isapprox(res.N_0, 2.0, rtol = 0.1)
    @test isapprox(res.k_bleach, k, rtol = 0.1)
    @test length(res.smoothed) == length(res.valid_frames) == length(counts)

    # Two datasets, the second recorded for a tenth of the frames, no decay: the frames it
    # never recorded are not zeros.
    flat = vcat([rand(rng, SMLMAnalysis.Poisson(5)) for _ in 1:2200], zeros(Int, 1800))
    located = [
        SMLMAnalysis.Emitter2DFit{Float64}(
            1.0, 1.0, 1000.0, 10.0, 0.01, 0.01, 30.0, 1.0; frame = mod1(t, 2000), dataset = cld(t, 2000)
        ) for t in eachindex(flat) for _ in 1:flat[t]
    ]
    two = SMLMAnalysis.BasicSMLD(
        located, IdealCamera(32, 32, 0.1), 2000, 2, Dict{String, Any}("frames_per_dataset" => [2000, 200])
    )
    counted, recorded = SMLMAnalysis._loc_per_frame(two)
    @test counted == flat && recorded == 1:2200
    @test SMLMAnalysis._estimate_bleaching_rate(counted, recorded) === nothing

    # Below one localization per frame the report keeps its digits; it printed 0.
    emitters = [
        GaussMLE.Emitter2DFitSigma{Float64}(
            1.0, 1.0, 1000.0, 10.0, 0.13, 0.01, 0.01, 0.0, 30.0, 1.0, 0.001, 0.5, t, 1, 0, 0
        ) for t in 1:10_000 for _ in 1:rand(rng, SMLMAnalysis.Poisson(0.4 * exp(-k * t)))
    ]
    smld = SMLMAnalysis.BasicSMLD(emitters, IdealCamera(32, 32, 0.1), 10_000, 1, Dict{String, Any}())
    mktempdir() do dir
        n = length(emitters)
        SMLMAnalysis._write_detectfit_stats(dir, smld, DetectFitConfig(), 1.0, n, n, 1, 10_000)
        b = match(r"b \(amplitude\)\*\*: ([0-9.]+) loc/frame", read(joinpath(dir, "stats.md"), String))
        @test b !== nothing && isapprox(parse(Float64, b[1]), 0.4, rtol = 0.15)
    end
end

@testset "Filter breakdown: every criterion, and an empty input" begin
    fit3d(z, σ_z) = SMLMAnalysis.Emitter3DFit{Float64}(
        1.0, 1.0, z, 1000.0, 10.0, 0.01, 0.01, σ_z, 30.0, 1.0
    )
    widths(σ) = GaussMLE.Emitter2DFitSigma{Float64}(
        1.0, 1.0, 1000.0, 10.0, σ, 0.01, 0.01, 0.0, 30.0, 1.0, 0.001, 0.5, 1, 1, 0, 0
    )
    smld(emitters) = SMLMAnalysis.BasicSMLD(emitters, IdealCamera(32, 32, 0.1), 10, 1, Dict{String, Any}())
    function reports(emitters, cfg)
        mktempdir() do dir
            analyze(smld(emitters), cfg; outdir = dir, step_number = 1, verbose = Verbosity.DETAILED)
            read(joinpath(dir, "01_filter", "stats.md"), String), read(joinpath(dir, "01_filter", "detailed_stats.md"), String)
        end
    end
    stats, detail = reports([fit3d(0.0, 0.02), fit3d(0.9, 0.02), fit3d(0.0, 0.2)], FilterConfig(z = (-0.4, 0.4), sigma_z = (0.0, 0.03)))
    @test occursin("- z: -400.0 - 400.0 nm", stats)
    @test occursin("- sigma_z: 0.0 - 30.0 nm", stats)
    @test occursin("| z ∈ [-400.0nm, 400.0nm] | 2 | 1 | 66.7% |", detail)
    @test occursin("| σ_z ∈ [0.0nm, 30.0nm] | 2 | 1 | 66.7% |", detail)

    _, detail = reports([widths(0.13), widths(0.13), widths(0.3)], FilterConfig(psf_sigma = (0.1, 0.2)))
    @test occursin("| PSF σ ∈ [100.0nm, 200.0nm] | 2 | 1 | 66.7% |", detail)

    _, detail = reports(typeof(widths(0.1))[], FilterConfig(photons = (500.0, Inf), precision = (0.0, 0.01)))
    @test occursin("| 0 | 0 | 0.0% |", detail)
end

@testset "Driftcorrect reports datasets and chunks apart" begin
    rng = MersenneTwister(3)
    sites = [(1 + 4.4 * rand(rng), 1 + 4.4 * rand(rng)) for _ in 1:40]
    emitters = [
        SMLMAnalysis.Emitter2DFit{Float64}(
            x + 2.0e-4 * f + 0.01 * randn(rng), y + 0.01 * randn(rng), 1000.0, 10.0,
            0.01, 0.01, 30.0, 1.0; frame = f
        ) for (x, y) in sites for f in rand(rng, 1:1000, 30)
    ]
    smld = SMLMAnalysis.BasicSMLD(emitters, IdealCamera(64, 64, 0.1), 1000, 1, Dict{String, Any}())
    for chunks in ((; n_chunks = 4), (; chunk_frames = 250))
        mktempdir() do dir
            cfg = DriftConfig(; degree = 1, dataset_mode = :continuous, chunks...)
            _, si = analyze(smld, cfg; outdir = dir, step_number = 1, verbose = Verbosity.DETAILED)
            @test si.summary[:n_datasets] == 1
            stats = read(joinpath(dir, "01_driftcorrect", "stats.md"), String)
            @test occursin("- **Datasets**: 1\n", stats)
            @test occursin("- **Chunks per dataset**: 4\n", stats)
            @test occursin("## Inter-Chunk Shifts", stats)
            @test occursin("# Per-Chunk Drift Details", read(joinpath(dir, "01_driftcorrect", "per_dataset.md"), String))
        end
    end
    # Chunks apply only to :continuous; with the default :registered they were dropped in silence.
    @test_logs (:warn, r"n_chunks/chunk_frames have no effect") match_mode = :any analyze(
        smld, DriftConfig(degree = 1, n_chunks = 4); verbose = Verbosity.SILENT
    )
end

@testset "frame connection reports the calibration's warning" begin
    # A calibration can be applied and still warn (molecules that seem to move); the report gave the
    # text only when the calibration was skipped.
    CalibrationResult = SMLMAnalysis.SMLMFrameConnection.CalibrationResult
    result(applied, warning) = CalibrationResult(
        map(fieldnames(CalibrationResult), fieldtypes(CalibrationResult)) do name, type
            name === :warning ? warning : name === :calibration_applied ? applied : type <: Number ? type(3) : type()
        end...
    )
    function report(cal)
        return mktempdir() do dir
            info = (; n_input = 100, n_combined = 60, n_filtered = 0, uncertainty_scale = 1.4, calibration = cal)
            SMLMAnalysis._write_frameconnect_stats(dir, FrameConnectConfig(), info, 0.1, 1.7)
            read(joinpath(dir, "stats.md"), String)
        end
    end
    moving = "the molecules seem to move"
    @test occursin("- **k (CRLB scale)**: 3.0", report(result(true, moving)))
    @test occursin("- **Warning**: $moving", report(result(true, moving)))
    @test !occursin("Warning", report(result(true, "")))
    @test occursin("- **Status**: skipped ($moving)", report(result(false, moving)))
    @test occursin("- **Localizations per track**: mean 1.7\n", report(nothing)) && occursin("1.4 times what their uncertainties allow", report(nothing))
end

@testset "a failed fit is in no track" begin
    # Frame connection leaves out a localization with an infinite uncertainty and gives it track_id 0.
    fit(frame, track_id, σ) = SMLMAnalysis.Emitter2DFit{Float64}(1.0, 1.0, 1000.0, 10.0, σ, σ, 30.0, 1.0; frame, track_id)
    smld(emitters) = SMLMAnalysis.BasicSMLD(emitters, IdealCamera(32, 32, 0.1), 10, 1)
    mean_length(emitters) = mktempdir(dir -> SMLMAnalysis._save_frameconnect_figures(dir, (; connected = smld(emitters))))
    failed = [fit(f, 0, Inf) for f in 1:5]
    @test mean_length([[fit(1, 1, 0.01), fit(2, 1, 0.01), fit(7, 2, 0.01), fit(8, 2, 0.01)]; failed]) == 2.0
    @test isnan(mean_length(failed))
end

@testset "the drift report does not judge a correction by its residual correlation" begin
    # It sees only a trend linear in frame number, which every fit removes, and preferred wrong
    # corrections.
    m = SMLMDriftCorrection.LegendrePolynomial(2, 2, 100; degree = 1)
    rc = (
        intra_summary = (mean_abs_corr_x = 0.012, mean_abs_corr_y = 0.034, mean_abs_corr_z = nothing),
        intra_per_dataset = [(dataset = d, n_locs = 500, corr_x = 0.01, corr_y = 0.03) for d in 1:2],
        inter = (corr_x = 0.02, corr_y = 0.05, corr_z = nothing),
    )
    rng = Xoshiro(1)
    emitters = [
        SMLMAnalysis.Emitter2DFit{Float64}(
            1 + (i % 10) + 0.01 * randn(rng), 5 + 0.01 * randn(rng), 1000.0, 10.0, 0.01, 0.01, 30.0, 1.0;
            frame = rand(rng, 1:100), dataset = 1 + i % 2
        ) for i in 1:1000
    ]
    smld = SMLMAnalysis.BasicSMLD(emitters, IdealCamera(128, 128, 0.1), 100, 2)
    mktempdir() do dir
        info = (history = Float64[], entropy = -2.0, residual_correlation = rc)
        SMLMAnalysis._write_drift_stats(dir, DriftConfig(), m, 1.0, 10.0, [0.0, 0.0], 100, true, 0, info)
        report = read(joinpath(dir, "stats.md"), String)
        @test !occursin(r"residual|correlation|corr_"i, report)
        @test occursin("- **Final entropy**: -2.0\n", report)
        # A higher degree lowers the entropy also when it follows noise, so no advice on that either.
        @test !occursin("lower is better", report)

        SMLMAnalysis._save_drift_residual_variance(dir, smld, 0)
        @test isfile(joinpath(dir, "drift_residual_variance.png"))
        text = read(joinpath(dir, "residual_variance.md"), String)
        @test !occursin(r"corr[ _|]", text)
        @test occursin("does not show that the correction is right", text) && !occursin("entropy", text)
    end
end
