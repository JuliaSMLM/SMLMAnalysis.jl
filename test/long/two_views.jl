using SMLMAnalysis
using GaussMLE
using Test
using Random
using Statistics
using TOML
using Logging

include("../two_view_movies.jl")

quiet(f) = with_logger(f, NullLogger())
message(f) = sprint(
    showerror, try
        f()
    catch err
        err
    end
)
warnings(f) = (log = Test.TestLogger(min_level = Logging.Warn); result = with_logger(f, log); (result, [l.message for l in log.logs]))

@testset "fits with a learned PSF and with two views" begin
    n, n_frames = 48, 40
    psf = psf_table()
    psfs = two_psfs(psf, n)
    region1, region2 = two_regions(n)
    camera = two_view_camera(n)
    boxer = BoxerConfig(boxsize = 11, psf_sigma = 0.15, min_photons = 300.0, backend = :cpu)
    fitter = GaussMLEConfig(backend = :cpu)
    views = TwoViewConfig(; region1, region2)
    molecules = isolated_molecules(Xoshiro(3), n, n_frames)
    # The last third shines in one view only, in turns.
    shares = [3k <= 2length(molecules) ? 0.5 : Float64(isodd(k)) for k in eachindex(molecules)]
    images = two_view_images(psfs, n, molecules, n_frames; shares)

    mktempdir() do dir
        one, two, turned = joinpath.(dir, ("one.h5", "two.h5", "turned.h5"))
        quiet() do
            MicroscopePSFs.save_psf(one, psf)
            MicroscopePSFs.save_psf(two, psfs)
            MicroscopePSFs.save_psf(turned, two_psfs(psf, n; turn = 2.0))
        end
        cfg = DetectFitConfig(; boxer, fitter, camera, psf_file = two, psf_z_range = (-0.5, 0.5), views)

        @testset "refused" begin
            resolve(; kw...) = message(() -> SMLMAnalysis._resolve_psf(DetectFitConfig(; boxer, kw...), camera))
            @test occursin("does not exist", resolve(psf_file = joinpath(dir, "none.h5")))
            @test occursin("another one", resolve(psf_file = one, fitter = GaussMLEConfig(psf_model = GaussianXYNB(0.15f0))))
            quiet() do
                @test occursin("PSFs of 2 views", resolve(psf_file = two))
                @test occursin("holds one PSF", resolve(; psf_file = one, views))
                MicroscopePSFs.save_psf(joinpath(dir, "gauss.h5"), MicroscopePSFs.GaussianPSF(0.13))
                @test occursin("GaussianPSF", resolve(psf_file = joinpath(dir, "gauss.h5")))
            end
            @test occursin("views needs the PSFs of two views", resolve(; views))
            @test occursin("no camera for the second", message(() -> quiet(() -> analyze((images, images), cfg))))
            whole = DetectFitConfig(; boxer, fitter, psf_file = two, views)
            @test occursin("smaller regions", message(() -> analyze(images, AnalysisConfig(whole; camera, roi = (x = 1:40, y = 1:40)))))
        end

        (smld, info) = quiet(() -> analyze(images, cfg; outdir = joinpath(dir, "out")))
        fits, found = smld.emitters, info.info.two_views
        k = nearest(molecules, fits)

        @testset "positions" begin
            @test eltype(fits) <: GaussMLE.Emitter3DFitJoint
            @test mean(>(0), k) >= 0.95
            even = [i for i in eachindex(molecules) if shares[i] == 0.5 && k[i] > 0]
            for f in (:x, :y, :z)
                pull = [(getfield(fits[k[i]], f) - getfield(molecules[i], f)) / getfield(fits[k[i]], Symbol(:σ_, f)) for i in even]
                @test 0.7 < std(pull) < 1.3
            end
            @test median(fits[k[i]].photons for i in even) ≈ 3000 rtol = 0.03
            @test smld.camera.pixel_edges_x ≈ 0:PX:(n * PX)        # of view 1
        end

        @testset "what the views say" begin
            one_sided = count(!=(0.5), shares)
            @test found.n_both + found.n_view1 + found.n_view2 + found.n_outside == length(molecules)
            @test found.n_view1 + found.n_view2 >= 0.9 * one_sided && min(found.n_view1, found.n_view2) > 0
            @test isempty(found.problem)
            @test all(abs.(found.shift_nm) .<= 4 .* found.shift_error_nm)
            @test 0.7 < found.scatter < 1.3
            @test found.share1 ≈ 0.5 atol = 0.02
        end

        @testset "files" begin
            out = joinpath(dir, "out", "01_detectfit")
            again = load_smld(joinpath(out, "smld_raw.h5"))
            @test eltype(again.emitters) == eltype(fits) && length(again.emitters) == length(fits)
            @test all(f -> [getfield(e, f) for e in again.emitters] == [getfield(e, f) for e in fits], fieldnames(eltype(fits)))
            config = TOML.parsefile(joinpath(out, "config.toml"))
            @test config["psf_file"] == two && config["views"]["region2"]["x"] == "57:1:104"
            @test config["fitter"]["psf_model"]["type"] == "JointSplinePSFModel" && filesize(joinpath(out, "config.toml")) < 5000
            @test TOML.parsefile(joinpath(out, "info.toml"))["two_views"]["n_both"] == found.n_both
            @test occursin("## Two views", read(joinpath(out, "stats.md"), String))
            @test all(f -> isfile(joinpath(out, f)), ("detection_overlay.png", "detection_overlay_view2.png", "registration.png"))
        end

        @testset "the same from two cameras, and from cut-out halves" begin
            half(r) = images[r.y, r.x, :]
            same(other) = [(e.x, e.y, e.z, e.photons, e.bg2) for e in other.emitters] == [(e.x, e.y, e.z, e.photons, e.bg2) for e in fits]
            camera1, camera2 = (SMLMAnalysis.crop_camera(camera, r.x, r.y) for r in (region1, region2))
            pair = DetectFitConfig(; boxer, fitter, camera = camera1, psf_file = two, psf_z_range = (-0.5, 0.5), views = TwoViewConfig(; camera2))
            @test same(quiet(() -> analyze((half(region1), half(region2)), pair; verbose = 0))[1])
            @test occursin("must be a pair", message(() -> quiet(() -> analyze(half(region1), pair; verbose = 0))))

            paths = joinpath.(dir, ("view1.h5", "view2.h5"))
            for (path, region) in zip(paths, (region1, region2))
                SMLMAnalysis.HDF5.h5open(path, "w") do f
                    f["Main/data"] = half(region)
                    SMLMAnalysis.HDF5.attrs(f["Main/data"])["dimension_order"] = "HWN"
                end
            end
            files = DetectFitConfig(;
                boxer, fitter, camera = camera1, psf_file = two, psf_z_range = (-0.5, 0.5), h5_format = :smart, path = paths[1],
                views = TwoViewConfig(; camera2, paths2 = paths[2])
            )
            @test same(quiet(() -> analyze(files; verbose = 0))[1])
        end

        @testset "a wrong registration" begin
            wrong = DetectFitConfig(; boxer, fitter, camera, psf_file = turned, views)
            ((_, info), said) = warnings(() -> analyze(images, wrong; verbose = 0))
            @test any(contains("do not fit together"), said)
            # The movie is turned by 1 degree, the file says 2.
            @test info.info.two_views.turn_mrad ≈ -1000 * deg2rad(1) rtol = 0.05
        end

        @testset "one view" begin
            camera1 = SMLMAnalysis.crop_camera(camera, region1.x, region1.y)
            (smld, info) = quiet(() -> analyze(images[region1.y, region1.x, :], DetectFitConfig(; boxer, fitter, camera = camera1, psf_file = one); verbose = 0))
            seen = filter(i -> shares[i] > 0, eachindex(molecules))
            k = nearest(molecules[seen], smld.emitters)
            @test eltype(smld.emitters) <: GaussMLE.Emitter3DFitGaussMLE && info.info.two_views === nothing
            @test mean(>(0), k) >= 0.95
            pull = [(smld.emitters[j].z - molecules[i].z) / smld.emitters[j].σ_z for (i, j) in zip(seen, k) if j > 0]
            @test 0.7 < std(pull) < 1.3
        end
    end
end

@testset "best possible errors, and limits" begin
    # Two focal planes 0.5 um apart, without astigmatism: neither view alone tells the side of focus.
    n, n_frames = 48, 120
    region1, region2 = two_regions(n)
    camera = two_view_camera(n)
    psfs = two_psfs(psf_table(; astigmatism = 0.0, axial = 1.0), n; z_offset = 0.5)
    molecules = isolated_molecules(Xoshiro(5), n, n_frames)
    images = two_view_images(psfs, n, molecules, n_frames; bg = 10.0)
    mktempdir() do dir
        file = joinpath(dir, "psf.h5")
        quiet(() -> MicroscopePSFs.save_psf(file, psfs))
        boxer = BoxerConfig(boxsize = 11, psf_sigma = 0.15, min_photons = 300.0, backend = :cpu)
        cfg = DetectFitConfig(; boxer, fitter = GaussMLEConfig(backend = :cpu), camera, psf_file = file, views = TwoViewConfig(; region1, region2))
        ((smld, info), said) = warnings(() -> analyze(images, cfg; verbose = 0))
        k = nearest(molecules, smld.emitters)
        @test mean(>(0), k) >= 0.95
        pairs = [(smld.emitters[j], m) for (m, j) in zip(molecules, k) if j > 0]
        for f in (:x, :y, :z)
            pull = [(getfield(e, f) - getfield(m, f)) / getfield(e, Symbol(:σ_, f)) for (e, m) in pairs]
            @test mean(<(5) ∘ abs, pull) >= 0.99
            @test 0.9 < std(filter(<(5) ∘ abs, pull)) < 1.1
        end
        @test !any(contains("registration"), said) && isempty(info.info.two_views.problem)
    end
end

@testset "the other steps on fits of two views" begin
    n, n_frames = 48, 60
    region1, region2 = two_regions(n)
    camera = two_view_camera(n)
    psfs = two_psfs(psf_table(), n)
    places = [(x = 1.0 + 1.4 * (k % 3), y = 1.0 + 1.4 * (k ÷ 3), z = 0.05 * k - 0.2) for k in 0:8]
    # On for two frames, off for two, and not equally bright: the calibration compares precise localizations with others.
    molecules = [molecule(p..., (700.0, 1500.0, 4000.0)[mod1(f ÷ 2 + k, 3)], f) for f in 1:(2n_frames) for (k, p) in enumerate(places) if (f + k) % 4 < 2]
    data = [two_view_images(psfs, n, [molecule(m.x, m.y, m.z, m.photons, m.frame - (d - 1) * n_frames) for m in molecules if fld1(m.frame, n_frames) == d], n_frames; seed = d) for d in 1:2]
    mktempdir() do dir
        file = joinpath(dir, "psf.h5")
        quiet(() -> MicroscopePSFs.save_psf(file, psfs))
        steps = [
            DetectFitConfig(
                boxer = BoxerConfig(boxsize = 11, psf_sigma = 0.15, min_photons = 300.0, overlap = 4.0, backend = :cpu),
                fitter = GaussMLEConfig(backend = :cpu), psf_file = file, views = TwoViewConfig(; region1, region2)
            ),
            FilterConfig(photons = (500.0, Inf), precision = (0.0, 0.05), z = (-0.4, 0.4), sigma_z = (0.0, 0.1)),
            FrameConnectConfig(max_frame_gap = 1, calibration = CalibrationConfig()),
            DriftConfig(degree = 1), DensityFilterConfig(n_sigma = 3.0, min_neighbors = 1), RenderConfig(zoom = 10),
            BaGoLConfig(n_iterations = 1000, burn_in = 500, se_adjust = 0.0, posterior_pixel_size = 0.02),
        ]
        ((result, info), said) = warnings(() -> analyze(data, AnalysisConfig(; camera, steps, outdir = dir)))
        raw = load_smld(joinpath(dir, "01_detectfit", "smld_raw.h5"))
        @test eltype(raw.emitters) <: GaussMLE.Emitter3DFitJoint
        @test median(e.bg2 for e in raw.emitters) ≈ 5 rtol = 0.1
        # Two frames to a track, in x, y and z.
        linked = stepinfo(info, :frameconnect)
        corrected = load_smld(joinpath(dir, "04_driftcorrect", "smld_corrected.h5"))
        @test eltype(corrected.emitters) <: SMLMAnalysis.Emitter3DFit
        @test linked.summary[:compression] ≈ 2 atol = 0.2
        @test linked.summary[:k_scale_z] ≈ 1 atol = 0.15
        @test contains(read(joinpath(dir, "03_frameconnect", "stats.md"), String), "**k for z**")
        place(e) = argmin(p -> hypot(e.x - p.x, e.y - p.y), places)
        for f in (:x, :y, :z)
            pull = [(getfield(e, f) - getfield(place(e), f)) / getfield(e, Symbol(:σ_, f)) for e in corrected.emitters]
            @test 0.8 < std(pull .- mean(pull)) < 1.2
        end
        # The grouping takes x and y, and says so.
        @test any(contains("z is left out"), said) && stepinfo(info, :bagol).summary[:z_left_out]
        @test contains(read(joinpath(dir, "07_bagol", "summary.txt"), String), "z is left out")
        @test 7 <= length(result.smld.emitters) <= 11
    end
end
