using Logging
using SMLMAnalysis
using SMLMFrameConnection
using SMLMDriftCorrection
using GaussMLE
using Test
using Random
using TOML
using Statistics

# Test-local fixtures for the "multi-target steps receive labels and colors"
# testset below. `struct` and `analyze` method definitions must be at module
# top level (not inside a `@testset` body), so they live here.

# A user `AbstractMultiTargetStep` that only records the keywords the
# orchestrator called it with -- stands in for a real cross-channel step.
const _recorded_labels_colors = Ref{Any}(nothing)

struct _RecordingMultiTargetStep <: SMLMAnalysis.AbstractMultiTargetStep end

function SMLMAnalysis.analyze(
        smlds::Vector{<:SMLMAnalysis.BasicSMLD}, cfg::_RecordingMultiTargetStep;
        outdir = nothing, step_number::Int = 0, verbose::Int = 0,
        labels::Vector{Symbol} = Symbol[], colors::Vector{Symbol} = Symbol[]
    )
    _recorded_labels_colors[] = (labels, colors)
    return (smlds, SMLMAnalysis.StepInfo(step_number, cfg, 0.0, Dict{Symbol, Any}()))
end

# A cheap per-channel step standing in for DetectFitConfig: hands back a
# pre-built BasicSMLD without running real detection/fitting, so phase 1 of
# `analyze(channels, MultiTargetConfig)` stays fast in this test.
struct _FakeChannelStep <: SMLMAnalysis.AbstractSMLMConfig
    smld::SMLMAnalysis.BasicSMLD
end

function SMLMAnalysis.analyze(
        ::Any, cfg::_FakeChannelStep;
        outdir = nothing, step_number::Int = 0, verbose::Int = 0,
        checkpoint::Int = Checkpoint.EXPENSIVE
    )
    return (cfg.smld, SMLMAnalysis.StepInfo(step_number, cfg, 0.0, Dict{Symbol, Any}()))
end

@testset "a second multi-channel run into the same folder names the files it did not write" begin
    smld(x) = SMLMAnalysis.BasicSMLD([SMLMAnalysis.Emitter2DFit{Float64}(x, 0.5, 1000.0, 10.0, 0.01, 0.01, 30.0, 1.0)], IdealCamera(16, 16, 0.1), 1, 1, Dict{String, Any}())
    channel(x) = (nothing, AnalysisConfig(_FakeChannelStep(smld(x)); camera = IdealCamera(16, 16, 0.1), verbose = Verbosity.SILENT))
    mktempdir() do dir
        run(labels, steps...) = analyze(
            [channel(0.4), channel(1.2)], MultiTargetConfig(; labels, colors = [:cyan, :magenta], outdir = dir, verbose = Verbosity.SILENT, steps = collect(steps))
        )
        composites = (CompositeRenderConfig(zoom = 2.0), CompositeRenderConfig(zoom = 4.0))
        @test_logs min_level = Logging.Warn run([:actin, :tubulin], composites...)
        @test_logs min_level = Logging.Warn run([:actin, :tubulin], composites...)
        # Another second channel and one composite less
        @test_logs min_level = Logging.Warn (:warn, r"smld_tubulin\.h5, composite.02_compositerender") run([:actin, :membrane], first(composites))
        @test isfile(joinpath(dir, "smld_tubulin.h5"))
    end
end

@testset "Multi-target step types" begin
    # Type hierarchy
    @test SMLMAnalysis.AbstractMultiTargetStep <: SMLMAnalysis.AbstractSMLMConfig
    @test CompositeRenderConfig <: SMLMAnalysis.AbstractMultiTargetStep
    @test CrossAlignConfig <: SMLMAnalysis.AbstractMultiTargetStep

    # CompositeRenderConfig defaults
    cr = CompositeRenderConfig()
    @test cr.strategy isa GaussianRender
    @test cr.zoom == 20.0
    @test cr.colors === nothing
    @test cr.clip_percentile === :auto
    @test cr.normalize_each === nothing
    @test cr.scalebar == true
    @test cr.scalebar_position == :br

    # CompositeRenderConfig with custom fields
    cr2 = CompositeRenderConfig(strategy = HistogramRender(), zoom = 10.0, colors = [:red, :blue])
    @test cr2.strategy isa HistogramRender
    @test cr2.zoom == 10.0
    @test cr2.colors == [:red, :blue]

    # CrossAlignConfig defaults
    ca = CrossAlignConfig()
    @test ca.align isa AlignConfig
    @test ca.align.method == :entropy
    @test ca.align.maxn == 100
    @test ca.align.histbinsize == 0.05

    # CrossAlignConfig custom: upstream AlignConfig passed through as-is
    ca2 = CrossAlignConfig(align = AlignConfig(method = :fft, maxn = 50, verbose = 1))
    @test ca2.align.method == :fft
    @test ca2.align.maxn == 50
    @test ca2.align.verbose == 1

    # step_name dispatch
    @test SMLMAnalysis.step_name(cr) == "compositerender"
    @test SMLMAnalysis.step_name(ca) == "crossalign"

    # analyze dispatch methods exist for multi-target steps
    @test hasmethod(analyze, Tuple{Vector{<:SMLMAnalysis.BasicSMLD}, CompositeRenderConfig})
    @test hasmethod(analyze, Tuple{Vector{<:SMLMAnalysis.BasicSMLD}, CrossAlignConfig})

    # MultiTargetConfig with steps vector
    mt = MultiTargetConfig(
        labels = [:A, :B],
        steps = [
            CompositeRenderConfig(zoom = 20.0),
            CrossAlignConfig(),
            CompositeRenderConfig(zoom = 10.0, strategy = HistogramRender()),
        ],
        outdir = "/tmp/test_mt",
    )
    @test length(mt.steps) == 3
    @test mt.steps[1] isa CompositeRenderConfig
    @test mt.steps[2] isa CrossAlignConfig
    @test mt.steps[3] isa CompositeRenderConfig
    @test mt.colors == [:cyan, :magenta]

    # AlignConfig/AlignInfo re-exports
    @test AlignConfig === SMLMDriftCorrection.AlignConfig
    @test AlignInfo === SMLMDriftCorrection.AlignInfo
end

@testset "multi-target config.toml is valid with two nested-config steps" begin
    # CompositeRenderConfig (strategy) and CrossAlignConfig (align) each carry a
    # nested config field. Written into the same multi_target_config.toml under
    # separate [[steps]] entries, a bare `[strategy]` / `[align]` table floats to
    # the document root and collides across steps -- TOML.parsefile then fails
    # with "key already defined". table_prefix="steps." scopes each nested table
    # to its own [[steps]] array element instead.
    mktempdir() do dir
        mt = MultiTargetConfig(
            labels = [:A, :B],
            steps = [
                CompositeRenderConfig(),
                CrossAlignConfig(),
                CompositeRenderConfig(),
            ],
            outdir = dir,
        )
        SMLMAnalysis._save_multitarget_config!(mt)
        parsed = TOML.parsefile(joinpath(dir, "multi_target_config.toml"))
        @test length(parsed["steps"]) == 3
        @test haskey(parsed["steps"][1], "strategy")
        # zoom follows the nested strategy field; it must stay on the step, not in [steps.strategy]
        @test parsed["steps"][1]["zoom"] == 20.0
        @test !haskey(parsed["steps"][1]["strategy"], "zoom")
        @test haskey(parsed["steps"][2], "align")
        @test haskey(parsed["steps"][3], "strategy")
    end
end

@testset "cross-align carries edge geometry with the emitters" begin
    # align_smld only moves emitters; edge-classification metadata
    # (edge_outer_polygon / edge_cells) must move with them or a saved
    # post-alignment SMLD pairs aligned emitters with a stale mask (Codex #51).
    CP = SMLMAnalysis.SMLMClustering.CellPolygon
    rng = MersenneTwister(11)
    cam = IdealCamera(64, 64, 0.1)
    N = 1500
    xs = 1.0 .+ 4.4 .* rand(rng, N); ys = 1.0 .+ 4.4 .* rand(rng, N)
    sq(x0, s) = NTuple{2, Float64}[(x0, x0), (x0 + s, x0), (x0 + s, x0 + s), (x0, x0 + s)]
    shiftpts(pts, dx, dy) = NTuple{2, Float64}[(p[1] + dx, p[2] + dy) for p in pts]

    outer_a = sq(1.0, 4.0)
    cells_a = [CP(sq(1.0, 4.0), [sq(1.5, 1.0)])]
    dx, dy = 0.094, 0.0
    outer_b = shiftpts(outer_a, dx, dy)
    cells_b = [
        CP(
            shiftpts(cells_a[1].outer, dx, dy),
            [shiftpts(h, dx, dy) for h in cells_a[1].holes]
        ),
    ]

    mkgeom(ddx, ddy, md) = SMLMAnalysis.BasicSMLD(
        [
            SMLMAnalysis.Emitter2DFit{Float64}(
                xs[i] + ddx, ys[i] + ddy, 1000.0,
                10.0, 0.01, 0.01, 50.0, 2.0; frame = 1 + (i % 10)
            ) for i in 1:N
        ],
        cam, 10, 1, md
    )
    a = mkgeom(0.0, 0.0, Dict{String, Any}("edge_outer_polygon" => outer_a, "edge_cells" => cells_a))
    b = mkgeom(dx, dy, Dict{String, Any}("edge_outer_polygon" => outer_b, "edge_cells" => cells_b))

    # Default CrossAlignConfig() uses AlignConfig's default transform=:shift, so
    # every vertex and every emitter is offset by the exact same [dx, dy] —
    # emitter shift and polygon-vertex shift must agree exactly (not just close).
    (aligned, si) = analyze([a, b], CrossAlignConfig(); verbose = 0)
    @test si.info isa SMLMAnalysis.CrossAlignInfo

    mean_x(s) = sum(e.x for e in s.emitters) / length(s.emitters)
    mean_y(s) = sum(e.y for e in s.emitters) / length(s.emitters)
    emitter_dx = mean_x(b) - mean_x(aligned[2])
    emitter_dy = mean_y(b) - mean_y(aligned[2])

    # Every vertex (outer ring, cell outer ring, and the cell's hole) must have
    # moved by the same [dx, dy] the emitters did, not merely a nearby amount.
    vertex_shift_matches(before, after) = all(
        isapprox(pb[1] - pa[1], emitter_dx; atol = 1.0e-9) &&
            isapprox(pb[2] - pa[2], emitter_dy; atol = 1.0e-9)
            for (pb, pa) in zip(before, after)
    )

    @test vertex_shift_matches(outer_b, aligned[2].metadata["edge_outer_polygon"])
    aligned_cell = aligned[2].metadata["edge_cells"][1]
    @test vertex_shift_matches(cells_b[1].outer, aligned_cell.outer)
    @test vertex_shift_matches(cells_b[1].holes[1], aligned_cell.holes[1])

    # The reference channel (aligned[1] === a) is never touched.
    @test aligned[1] === a
    @test aligned[1].metadata["edge_outer_polygon"] == outer_a
    @test aligned[1].metadata["edge_cells"][1].outer == cells_a[1].outer
end

@testset "channels align when their cameras see different fields" begin
    # The same molecules in both channels, the second shifted by (80, -50) nm. Its camera sees a part of the first
    # one's field, or has pixels of another size.
    rng = Xoshiro(3)
    sites = [(1 + 10rand(rng), 1 + 10rand(rng)) for _ in 1:200]
    channel(camera, shift) = SMLMAnalysis.BasicSMLD(
        [
            SMLMAnalysis.Emitter2DFit{Float64}(x + shift[1] + 0.01randn(rng), y + shift[2] + 0.01randn(rng), 1000.0, 10.0, 0.01, 0.01, 30.0, 1.0; frame)
                for (x, y) in sites for frame in 1:5 if 2 < x < 8 && 2 < y < 8
        ], camera, 5, 1
    )
    first_channel = channel(IdealCamera(128, 128, 0.1), (0.0, 0.0))
    for camera in (IdealCamera(100, 90, 0.1), IdealCamera(128, 128, 0.1005))
        (aligned, _) = SMLMAnalysis.crossalign_step([first_channel, channel(camera, (0.08, -0.05))], CrossAlignConfig(); verbose = Verbosity.SILENT)
        pairs = zip(aligned[1].emitters, aligned[2].emitters)      # the same molecules in the same order
        @test mean(b.x - a.x for (a, b) in pairs) ≈ 0 atol = 0.004
        @test mean(b.y - a.y for (a, b) in pairs) ≈ 0 atol = 0.004
    end
end

@testset "cross-align drops edge geometry under :affine alignment" begin
    # align_smld's :affine transform composes two sequential affine passes,
    # but info.diagnostic only records each pass's own coefficients summed
    # together, which is NOT the composed map (Codex measured a 50nm
    # mismatch at x=50μm with a=0.1, a2=0.01). Recovering the exact composed
    # map from the aligned emitter positions is unsound in general
    # (degenerate/collinear layouts give a spurious exact fit) and Float32
    # data can legitimately fail a tight residual tolerance, so the ruling is
    # to not carry geometry through :affine at all: both metadata keys are
    # dropped, with one @warn per channel.
    CP = SMLMAnalysis.SMLMClustering.CellPolygon
    cam = IdealCamera(16, 16, 0.1)
    em = [SMLMAnalysis.Emitter2DFit{Float64}(0.1i, 0.1i, 1000.0, 5.0, 0.01, 0.01, 20.0, 0.5; frame = i) for i in 1:3]
    outer = NTuple{2, Float64}[(1.0, 1.0), (3.0, 1.0), (3.0, 3.0), (1.0, 3.0)]
    hole = NTuple{2, Float64}[(1.5, 1.5), (2.0, 1.5), (2.0, 2.0)]
    md = Dict{String, Any}("edge_outer_polygon" => outer, "edge_cells" => [CP(outer, [hole])])
    ref = SMLMAnalysis.BasicSMLD(em, cam, 3, 1, Dict{String, Any}())
    chan = SMLMAnalysis.BasicSMLD(em, cam, 3, 1, deepcopy(md))
    aligned = [ref, chan]

    info = SMLMDriftCorrection.AlignInfo(
        [zeros(2), zeros(2)],
        SMLMDriftCorrection.AbstractAlignTransform[
            SMLMDriftCorrection.AffineTransform2D(0.0, 1.0, 0.0, 0.0),
            SMLMDriftCorrection.AffineTransform2D(0.0, 1.0, 0.0, 0.0),
        ],
        0.01, :entropy, :affine, :cpu, nothing
    )

    @test_logs (:warn, r"not carried through :affine") SMLMAnalysis._align_edge_geometry!(aligned, info)
    @test !haskey(aligned[2].metadata, "edge_outer_polygon")
    @test !haskey(aligned[2].metadata, "edge_cells")
    @test aligned[1].metadata == Dict{String, Any}()   # reference untouched
end

@testset "multi-target steps receive labels and colors" begin
    # Every multi-target step's analyze() is called with both `labels` and
    # `colors`, whether or not it reads either -- this must fail before the
    # fix (the old `_multitarget_extra_kwargs` dispatch only forwarded the one
    # keyword each built-in step declared, so a user step reading neither, or
    # both, never saw them).
    cam = IdealCamera(8, 8, 0.1)
    mk(dx) = SMLMAnalysis.BasicSMLD(
        [
            SMLMAnalysis.Emitter2DFit{Float64}(
                1.0 + dx, 1.0, 1000.0, 10.0, 0.01, 0.01, 50.0, 2.0; frame = 1
            ),
        ],
        cam, 1, 1, Dict{String, Any}()
    )
    channel_cfg(smld) = AnalysisConfig(camera = cam, steps = [_FakeChannelStep(smld)])

    mt = MultiTargetConfig(
        labels = [:A, :B], colors = [:red, :green],
        steps = [_RecordingMultiTargetStep()],
        outdir = mktempdir(),
    )
    _recorded_labels_colors[] = nothing
    analyze(
        [
            (zeros(Float32, 1, 1, 1), channel_cfg(mk(0.0))),
            (zeros(Float32, 1, 1, 1), channel_cfg(mk(0.1))),
        ], mt
    )
    @test _recorded_labels_colors[] == (mt.labels, mt.colors)
end

@testset "multi-target config.toml escapes the output folder" begin
    # A quote cannot be in a Windows folder name; there every path holds backslashes.
    folder = Sys.iswindows() ? "ab" : "a\"b"
    mktempdir() do dir
        mt = MultiTargetConfig(labels = [Symbol("a\"b")], outdir = joinpath(dir, folder))
        mkpath(mt.outdir)
        SMLMAnalysis._save_multitarget_config!(mt)
        parsed = TOML.parsefile(joinpath(mt.outdir, "multi_target_config.toml"))
        @test parsed["outdir"] == mt.outdir
        @test parsed["labels"] == ["a\"b"]
    end
end

@testset "composite render called directly uses its own colors" begin
    rng = MersenneTwister(5)
    channel() = SMLMAnalysis.BasicSMLD(
        [
            SMLMAnalysis.Emitter2DFit{Float64}(
                3.2 * rand(rng), 3.2 * rand(rng), 1000.0, 10.0, 0.02, 0.02, 30.0, 1.0
            ) for _ in 1:50
        ], IdealCamera(32, 32, 0.1), 1, 1, Dict{String, Any}()
    )
    smlds = [channel(), channel()]
    image(cfg; kw...) = mktempdir() do dir
        analyze(smlds, cfg; outdir = dir, step_number = 1, verbose = Verbosity.SILENT, kw...)
        read(joinpath(dir, "01_compositerender", "gaussianrender_5x.png"))
    end
    own = CompositeRenderConfig(zoom = 5.0, colors = [:red, :green])
    @test image(own) == image(CompositeRenderConfig(zoom = 5.0); colors = [:red, :green])
    @test image(own) != image(CompositeRenderConfig(zoom = 5.0))
    @test image(own; colors = [:cyan, :magenta]) == image(CompositeRenderConfig(zoom = 5.0))  # the keyword wins
    @test image(CompositeRenderConfig(zoom = 5.0)) == image(CompositeRenderConfig(zoom = 5.0); colors = [:cyan, :magenta])
    # More channels than the default palette has colors, with colors given.
    seven = [channel() for _ in 1:7]
    cfg7 = CompositeRenderConfig(zoom = 5.0, colors = repeat([:red], 7))
    @test analyze(seven, cfg7; verbose = Verbosity.SILENT)[2].summary[:n_channels] == 7
end

@testset "crosscorr of independent channels is 1 when some lie outside the field" begin
    # Uniform random channels moved by 0.3 um, as drift correction or alignment can do: the
    # part outside the field gave g(r) near 5 at short distances.
    rng = MersenneTwister(4)
    channel() = SMLMAnalysis.BasicSMLD(
        [
            SMLMAnalysis.Emitter2DFit{Float64}(
                6.4 * rand(rng) + 0.3, 6.4 * rand(rng) + 0.3, 1000.0, 10.0, 0.01, 0.01, 30.0, 1.0
            ) for _ in 1:4000
        ], IdealCamera(64, 64, 0.1), 1, 1, Dict{String, Any}()
    )
    cfg = CrossCorrConfig(r_max = 0.5, dr = 0.05)
    g = mean(SMLMAnalysis._compute_crosscorr(channel(), channel(), cfg)[2] for _ in 1:10)
    # Moved by 0.3 um, a 0.3 um strip of the field is empty: g is 1 over the filled fraction.
    filled = (6.1 / 6.4)^2
    @test all(isapprox.(g, 1 / filled; rtol = 0.08))

    # The report counts what the curve used; without the edge correction that is everything.
    a, b = channel(), channel()
    inside(s) = count(e -> e.x <= 6.4 && e.y <= 6.4, s.emitters)
    mktempdir() do dir
        _, si = analyze([a, b], cfg; outdir = dir, step_number = 1)
        @test (si.info.n_a, si.info.n_b) == (inside(a), inside(b))
        @test occursin("$(4000 - inside(a)) outside the camera field left out", read(joinpath(dir, "01_crosscorr", "stats.md"), String))
    end
    plain = CrossCorrConfig(r_max = 0.5, dr = 0.05, edge_correction = false)
    @test analyze([a, b], plain; verbose = Verbosity.SILENT)[2].info.n_a == 4000

    foreach(e -> e.x += 10, b.emitters)
    @test_logs (:warn, r"no localizations to correlate in channel Ch2") analyze([a, b], cfg; verbose = Verbosity.SILENT)
end

@testset "crosscorr of independent channels is 1 when the cameras see different fields" begin
    rng = MersenneTwister(6)
    channel(x0, y0, nx, ny) = SMLMAnalysis.BasicSMLD(
        [
            SMLMAnalysis.Emitter2DFit{Float64}(x0 + 0.1nx * rand(rng), y0 + 0.1ny * rand(rng), 1000.0, 10.0, 0.01, 0.01, 30.0, 1.0)
                for _ in 1:(nx * ny)
        ], IdealCamera(collect(x0 .+ 0.1 .* (0:nx)), collect(y0 .+ 0.1 .* (0:ny))), 1, 1, Dict{String, Any}()
    )
    # B sees half of A's field, a quarter of it, more than A, and a field shifted against A's
    for (a, b) in (((0.0, 0.0, 128, 128), (0.0, 0.0, 64, 128)), ((0.0, 0.0, 128, 128), (3.2, 3.2, 64, 64)), ((3.2, 3.2, 64, 64), (0.0, 0.0, 128, 128)), ((0.0, 0.0, 96, 96), (4.8, 0.0, 96, 96)))
        cfg = CrossCorrConfig(r_max = 1.0, dr = 0.1)
        runs = [SMLMAnalysis._compute_crosscorr(channel(a...), channel(b...), cfg) for _ in 1:12]
        g = mean(getindex.(runs, 2))
        @test all(isapprox.(g[2:end], 1; atol = 0.05))
        @test runs[1][3] ≈ 0.01 * b[3] * b[4]          # the field of B's camera
        # Without the edge correction too the localizations of A outside B's field do not count
        g = mean(SMLMAnalysis._compute_crosscorr(channel(a...), channel(b...), CrossCorrConfig(r_max = 0.2, dr = 0.1, edge_correction = false))[2] for _ in 1:12)
        @test isapprox(g[2], 1; atol = 0.08)
    end
    # Fields that do not meet: nothing to correlate, and it says so
    @test_logs (:warn, r"no localizations to correlate in channel Ch1") match_mode = :any analyze(
        [channel(0.0, 0.0, 32, 32), channel(6.4, 0.0, 32, 32)], CrossCorrConfig(); verbose = Verbosity.SILENT
    )
end

@testset "the composite's README names the colors each image was drawn with" begin
    smld(x) = SMLMAnalysis.BasicSMLD([SMLMAnalysis.Emitter2DFit{Float64}(x, 0.5, 1000.0, 10.0, 0.01, 0.01, 30.0, 1.0)], IdealCamera(16, 16, 0.1), 1, 1, Dict{String, Any}())
    channel(x) = (nothing, AnalysisConfig(_FakeChannelStep(smld(x)); camera = IdealCamera(16, 16, 0.1), verbose = Verbosity.SILENT))
    mktempdir() do dir
        config = MultiTargetConfig(
            labels = [:actin, :tubulin], colors = [:cyan, :magenta], outdir = dir, verbose = Verbosity.SILENT,
            steps = [CompositeRenderConfig(zoom = 2.0), CompositeRenderConfig(zoom = 4.0, colors = [:magenta, :cyan])]
        )
        analyze([channel(0.4), channel(1.2)], config)
        lines = filter(contains("colors:"), readlines(joinpath(dir, "composite", "README.md")))
        @test lines == ["  - colors: actin is cyan, tubulin is magenta", "  - colors: actin is magenta, tubulin is cyan"]
    end
end

@testset "crosscorr stays within r_max, and at 1 where circles leave a small field" begin
    at(x, y) = SMLMAnalysis.Emitter2DFit{Float64}(x, y, 1000.0, 10.0, 0.01, 0.01, 30.0, 1.0)
    smld(emitters, n) = SMLMAnalysis.BasicSMLD(emitters, IdealCamera(n, n, 0.1), 1, 1, Dict{String, Any}())
    # 0.07 / 0.01 is a little above 7: an eighth bin counted pairs 75 nm apart.
    r, g, _ = SMLMAnalysis._compute_crosscorr(smld([at(1.0, 1.0)], 20), smld([at(1.075, 1.0)], 20), CrossCorrConfig(r_max = 0.07, dr = 0.01))
    @test length(r) == 7 && all(iszero, g)
    @test all(k -> length(SMLMAnalysis._compute_crosscorr(smld([at(1.0, 1.0)], 20), smld([at(1.0, 1.0)], 20), CrossCorrConfig(r_max = k / 100, dr = 0.01))[1]) == k, 1:60)
    @test length(SMLMAnalysis._compute_crosscorr(smld([at(1.0, 1.0)], 20), smld([at(1.0, 1.0)], 20), CrossCorrConfig(r_max = 0.075, dr = 0.01))[1]) == 8
    # In a field of 1 µm the circles of the middle have no part inside it beyond 0.71 µm; g fell to 0.72 at 0.98 µm and 0.4 at 1.2 µm.
    rng = MersenneTwister(9)
    points() = smld([at(rand(rng), rand(rng)) for _ in 1:1000], 10)
    g = mean(SMLMAnalysis._compute_crosscorr(points(), points(), CrossCorrConfig(r_max = 1.25, dr = 0.05))[2] for _ in 1:60)
    @test all(isapprox.(g[1:20], 1; atol = 0.03)) && all(isapprox.(g[21:25], 1; atol = 0.08))
    # The field's diagonal is 1.41 µm: nothing can be measured beyond it, and the peak is not looked for there.
    a = points()
    r, g, _ = SMLMAnalysis._compute_crosscorr(a, a, CrossCorrConfig(r_max = 1.6, dr = 0.1))
    @test all(isnan, g[r .> 1.42]) && !any(isnan, g[r .< 1.3])
    @test SMLMAnalysis._crosscorr_peak(r, g) == (maximum(filter(!isnan, g)), r[1])
    mktempdir() do dir
        (_, si) = analyze([a, a], CrossCorrConfig(r_max = 1.6, dr = 0.1); outdir = dir, verbose = Verbosity.STANDARD)
        @test si.summary[:peak_g] == round(maximum(filter(!isnan, g)), digits = 3)
        @test isfile(joinpath(only(readdir(dir; join = true)), "crosscorr_gr.png"))
    end
end
