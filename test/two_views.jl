using SMLMAnalysis
using GaussMLE
using Test
using Random
using Statistics
using TOML
using Logging

include("two_view_movies.jl")

quiet(f) = with_logger(f, NullLogger())
message(f) = sprint(
    showerror, try
        f()
    catch err
        err
    end
)
warnings(f) = (log = Test.TestLogger(min_level = Logging.Warn); result = with_logger(f, log); (result, [l.message for l in log.logs]))

@testset "settings of a learned PSF and of two views" begin
    a, b = two_regions(64)
    @test DetectFitConfig().psf_file === DetectFitConfig().psf_z_range === DetectFitConfig().views === nothing
    @test TwoViewConfig(region1 = a, region2 = b).origin === :chip
    @test TwoViewConfig(camera2 = IdealCamera(8, 8, PX)).region1 === nothing
    @test TwoViewConfig(region1 = a, region2 = b, pair_distance = 1).pair_distance === 1.0

    @test occursin("where the views are", message(() -> TwoViewConfig(region1 = a)))
    @test occursin("share pixels", message(() -> TwoViewConfig(region1 = a, region2 = (x = 60:100, y = 1:64))))
    @test occursin("origin", message(() -> TwoViewConfig(region1 = a, region2 = b, origin = :corner)))
    @test occursin("runs backward", message(() -> TwoViewConfig(region1 = a, region2 = (x = 136:-1:73, y = 1:64))))
    @test occursin("region2", message(() -> TwoViewConfig(region1 = a, region2 = (x = 73:2:136, y = 1:64))))
    @test occursin("region1", message(() -> TwoViewConfig(region1 = (1:64, 1:64), region2 = b)))
    @test occursin("pair_distance", message(() -> TwoViewConfig(region1 = a, region2 = b, pair_distance = 0)))

    @test occursin("psf_z_range", message(() -> DetectFitConfig(psf_z_range = (-0.5, 0.5))))
    @test occursin("psf_z_range", message(() -> DetectFitConfig(psf_file = "psf.h5", psf_z_range = (0.5, -0.5))))
    second = TwoViewConfig(camera2 = IdealCamera(8, 8, PX), paths2 = ["c.h5"])
    @test occursin("1 files for view 2", message(() -> DetectFitConfig(paths = ["a.h5", "b.h5"], views = second)))
end

@testset "image and camera of each view" begin
    ny, nx, n_frames = 12, 30, 2
    images = reshape(Float32.(1:(ny * nx * n_frames)), ny, nx, n_frames)
    map = reshape(Float64.(1:(ny * nx)), ny, nx)
    camera = SCMOSCamera(nx, ny, PX, 1.0 .+ map; offset = 2 .* map, gain = 3 .* map, qe = 0.9)
    views = TwoViewConfig(region1 = (x = 1:10, y = 2:11), region2 = (x = 15:30, y = 1:12))
    (i1, c1, i2, c2) = SMLMAnalysis._split_views(views, images, camera, nothing, nothing)
    @test i1 == images[2:11, 1:10, :] && i2 == images[:, 15:30, :]
    @test c1.pixel_edges_y == camera.pixel_edges_y[2:12] && c2.pixel_edges_x == camera.pixel_edges_x[15:31]
    @test c1.gain == camera.gain[2:11, 1:10] && c2.offset == camera.offset[:, 15:30] && c2.readnoise == camera.readnoise[:, 15:30]
    @test c2.qe == camera.qe

    # A mirrored half read the right way round, each view counted from its first pixel.
    views = TwoViewConfig(region1 = (x = 1:10, y = 11:-1:2), region2 = (x = 15:30, y = 1:12), origin = :view)
    (i1, c1, _, c2) = SMLMAnalysis._split_views(views, images, camera, nothing, nothing)
    @test i1 == images[11:-1:2, 1:10, :] && c1.gain == camera.gain[11:-1:2, 1:10]
    @test c1.pixel_edges_y ≈ 0:PX:1.0 && c2.pixel_edges_x ≈ 0:PX:1.6

    beyond = TwoViewConfig(region1 = (x = 1:10, y = 1:12), region2 = (x = 15:31, y = 1:12))
    @test occursin("beyond the camera's 30 columns", message(() -> SMLMAnalysis._split_views(beyond, images, camera, nothing, nothing)))
    other = TwoViewConfig(camera2 = camera)
    @test occursin("2 and 1 frames", message(() -> SMLMAnalysis._split_views(other, images, camera, images[:, :, 1:1], camera)))
end

# Molecules fitted in each view by itself: view 2 lies at `shift(x, y)` nm from where the registration puts it, with errors of 10 nm.
function differences(shift; n = 400, n_datasets = 1, rng = Xoshiro(1), scatter = 1.0)
    return map(1:n) do k
        x, y, ds = 6 * rand(rng), 6 * rand(rng), mod1(k, n_datasets)
        (dx, dy) = (shift(x, y, ds) .+ 10 .* scatter .* (randn(rng), randn(rng))) ./ 1000
        (; x, y, dx, dy, vx = 1.0e-4, vy = 1.0e-4, share = 0.5, dataset = ds)
    end
end

@testset "is the registration right" begin
    model = (transmission = (0.5f0, 0.5f0), registration = [1.0 0 7; 0 1 0])
    counts = (n_both = 400, n_view1 = 0, n_view2 = 0, n_outside = 0)
    none = SMLMAnalysis._ViewOffsets()
    judge(shift; n_datasets = 1, kw...) = SMLMAnalysis._two_view_info(differences(shift; n_datasets, kw...), none, counts, model, 0.3, n_datasets)

    right = judge((x, y, ds) -> (0, 0))
    @test isempty(right.problem) && right.n_checked == 400
    @test right.scatter ≈ 1 atol = 0.15
    @test all(abs.(right.shift_nm) .< 4 .* right.shift_error_nm)
    @test isempty(judge((x, y, ds) -> (5, 0)).problem)
    shifted = judge((x, y, ds) -> (15, 0))
    @test contains(shifted.problem, "do not fit together")
    @test shifted.shift_nm[1] ≈ 15 atol = 3
    turned = judge((x, y, ds) -> (-10 * (y - 3), 10 * (x - 3)))      # 10 mrad about the middle
    @test contains(turned.problem, "turned by")
    @test turned.turn_mrad ≈ 10 rtol = 0.1
    larger = judge((x, y, ds) -> (10 * (x - 3), 10 * (y - 3)))
    @test contains(larger.problem, "do not fit together")
    @test larger.scale_percent ≈ 1 rtol = 0.1
    @test contains(judge((x, y, ds) -> (0, 0); scatter = 12).problem, "one molecule in both views mostly is not")
    moved = judge((x, y, ds) -> (ds == 3 ? 30 : 0, 0); n_datasets = 5)
    @test contains(moved.problem, "in dataset 3")
    @test moved.shift_by_dataset_nm[1, 3] ≈ 30 atol = 6
    @test SMLMAnalysis._two_view_info(differences((x, y, ds) -> (50, 0); n = 4), none, counts, model, 0.3, 1).problem == ""

    # Distances between all molecules of both views in a frame: even, with a peak where a molecule meets itself.
    function offsets(peak; n = 2000, rng = Xoshiro(2))
        even = filter(d -> hypot(d...) <= 3, [(6 * rand(rng) - 3, 6 * rand(rng) - 3) for _ in 1:n])
        own = peak === nothing ? eltype(even)[] : [peak .+ 0.03 .* (randn(rng), randn(rng)) for _ in 1:200]
        return SMLMAnalysis._ViewOffsets(vcat(even, own), 300, 300)
    end
    lost(o) = SMLMAnalysis._lost_registration(o, 0.3, model)
    @test lost(offsets((0.0, 0.0))) == ""
    @test contains(lost(offsets((1.2, -0.5))), "1.2 um in x and -0.5 um in y")
    @test contains(lost(offsets(nothing)), "no more than by chance")
    @test lost(SMLMAnalysis._ViewOffsets()) == ""
end

@testset "a short movie of two views" begin
    n, n_frames = 40, 12
    region1, region2 = two_regions(n)
    camera = two_view_camera(n)
    psfs = two_psfs(psf_table(; axial = 0.5), n)
    molecules = isolated_molecules(Xoshiro(3), n, n_frames)
    shares = [(0.5, 0.5, 1.0, 0.0)[mod1(k, 4)] for k in eachindex(molecules)]       # a quarter shines in view 1 only, a quarter in view 2
    images = two_view_images(psfs, n, molecules, n_frames; shares)
    mktempdir() do dir
        file = joinpath(dir, "psf.h5")
        quiet(() -> MicroscopePSFs.save_psf(file, psfs))
        boxer = BoxerConfig(boxsize = 11, psf_sigma = 0.15, min_photons = 300.0, backend = :cpu)
        cfg = DetectFitConfig(; boxer, fitter = GaussMLEConfig(backend = :cpu), camera, psf_file = file, views = TwoViewConfig(; region1, region2))
        (smld, info) = quiet(() -> analyze(images, cfg; verbose = 0))
        k = nearest(molecules, smld.emitters)
        @test mean(>(0), k) >= 0.95
        for f in (:x, :y)
            error = [getfield(smld.emitters[j], f) - getfield(m, f) for (m, j) in zip(molecules, k) if j > 0]
            @test sqrt(mean(abs2, error)) < 0.008
        end
        found = info.info.two_views
        @test found.n_both >= 15 && found.n_view1 >= 7 && found.n_view2 >= 7 && isempty(found.problem)

        again = load_smld(save_smld(joinpath(dir, "saved.h5"), smld))
        @test eltype(again.emitters) == eltype(smld.emitters) <: GaussMLE.Emitter3DFitJoint
        @test all(f -> [getfield(e, f) for e in again.emitters] == [getfield(e, f) for e in smld.emitters], fieldnames(eltype(smld.emitters)))
    end
end
