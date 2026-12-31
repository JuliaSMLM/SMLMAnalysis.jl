using SMLMAnalysis
using Logging
using Random
using Statistics
using Test
using TOML

# SMLMAnalysis's own use of SMLMio's MIC readers: how DetectFit turns a file into image
# stacks and a camera. The readers themselves (layouts, tags, calibration maps) are tested
# in SMLMio. Arrays are non-square (ny = 5, nx = 7), content 100y + x, so a swapped axis
# shows in the shape and the values.

const _NY, _NX = 5, 7
_stack(nf; add = 0.0f0) = Float32[100y + x + 1000f + add for y in 1:_NY, x in 1:_NX, f in 1:nf]

# blocks: [y, x, frame] arrays or [y, x] matrices (a one-frame block stored as 2-D),
# written tagged with their layout; maps: write the three calibration maps.
function _write_mic(path, blocks; maps = false, gain = 2.0f0, offset = 100.0f0, map_size = size(first(blocks))[1:2])
    H5 = SMLMAnalysis.HDF5
    return H5.h5open(path, "w") do f
        md = H5.create_group(f, "Metadata")
        H5.attrs(md)["Version"] = "SEQv2"
        for (i, b) in enumerate(blocks)
            dk = "Data" * lpad(i, 4, '0')
            g = H5.create_group(f, "Channel01/Zposition001/$dk")
            g[dk] = round.(UInt16, b)
            H5.attrs(g[dk])["dimension_order"] = ndims(b) == 2 ? "y,x" : "y,x,frame"
        end
        if maps
            cg = H5.create_group(f, "Calibration")
            cg["CCDOffset"] = fill(offset, map_size)
            cg["CCDVar"] = fill(4.0f0, map_size)
            cg["Gain"] = gain isa AbstractMatrix ? gain : fill(gain, map_size)       # counts per photoelectron
        end
    end
end

@testset "DetectFit on a MIC file without calibration gives an actionable error" begin
    mktempdir() do dir
        path = joinpath(dir, "uncalibrated.h5")
        _write_mic(path, [_stack(3)])
        err = try
            analyze(DetectFitConfig(path = path, pixel_size = 0.1); verbose = Verbosity.SILENT)
        catch e
            e
        end
        @test err isa ArgumentError
        @test occursin(path, sprint(showerror, err))
        # a camera passed in is used as given, with no calibration needed
        camera = IdealCamera(1:_NX, 1:_NY, 0.1)
        @test SMLMAnalysis._auto_camera(DetectFitConfig(path = path, camera = camera)) === camera

        path = joinpath(dir, "calibrated.h5")
        _write_mic(path, [_stack(3)]; maps = true)
        cam = SMLMAnalysis._auto_camera(DetectFitConfig(path = path, pixel_size = 0.1))
        @test cam isa SCMOSCamera
        @test size(cam.offset) == (_NY, _NX)
    end
end

@testset "DetectFit sources: frame ranges across MIC blocks and one-frame 2-D blocks" begin
    mktempdir() do dir
        path = joinpath(dir, "ranges.h5")
        blocks = [_stack(4), _stack(3; add = 5000.0f0), _stack(2; add = 10_000.0f0)]
        _write_mic(path, blocks)
        full = cat(blocks...; dims = 3)
        # within a block, across a boundary, an exact block end, the last frame, everything
        for frames in (2:3, 3:6, 2:4, 9:9, 1:9)
            source = (path = path, frame_range = frames, format = :mic)
            @test SMLMAnalysis._load_source(source, Verbosity.SILENT) == full[:, :, frames]
        end
        for (i, b) in enumerate(blocks)
            source = (path = path, block = i, format = :mic)
            @test SMLMAnalysis._load_source(source, Verbosity.SILENT) == b
        end

        # A one-frame block stored as a 2-D dataset reaches DetectFit as a one-frame stack,
        # read as a block or as part of a frame range.
        path = joinpath(dir, "twod.h5")
        frame = _stack(1)[:, :, 1]
        following = _stack(2; add = 5000.0f0)
        _write_mic(path, [frame, following])
        one = SMLMAnalysis._load_source((path = path, block = 1, format = :mic), Verbosity.SILENT)
        @test size(one) == (_NY, _NX, 1)
        @test one[:, :, 1] == frame
        both = SMLMAnalysis._load_source(
            (path = path, frame_range = 1:2, format = :mic), Verbosity.SILENT
        )
        @test both == cat(reshape(frame, _NY, _NX, 1), following[:, :, 1:1]; dims = 3)
    end
end

# A movie of molecules with 1000 photons on a background of 5, in photoelectrons, `ny` x 48 pixels of 0.1 µm.
function _movie(seed; ny = 40)
    rng = Xoshiro(seed)
    molecules = [
        SMLMAnalysis.Emitter2DFit{Float64}(0.5 + 3.8 * rand(rng), 0.5 + (0.1ny - 1) * rand(rng), 1000.0, 0.0, 0.0, 0.0, 0.0, 0.0; frame)
            for frame in 1:60
    ]
    smld = SMLMAnalysis.BasicSMLD(molecules, IdealCamera(48, ny, 0.1), 60, 1)
    (images, _) = SMLMAnalysis.gen_images(smld, SMLMAnalysis.MicroscopePSFs.GaussianPSF(0.13); bg = 0.0, support = 1.2, sampling = 4)
    Random.seed!(seed)
    return SMLMAnalysis.SMLMSim.poisson_noise(images .+ 5.0)
end

@testset "each MIC file is fitted with its own calibration" begin
    mktempdir() do dir
        # The same light in two files, the second recorded with half the counts per photoelectron.
        file(name, gain; maps = true, ny = 40, kwargs...) =
            (path = joinpath(dir, name); _write_mic(path, [_movie(1; ny) .* gain .+ 100]; maps, gain = Float32(gain), kwargs...); path)
        a, b = file("a.h5", 4.0), file("b.h5", 2.0)
        config(; kwargs...) = DetectFitConfig(;
            boxer = BoxerConfig(boxsize = 9, psf_sigma = 0.13, min_photons = 300.0, backend = :cpu),
            fitter = GaussMLEConfig(psf_model = GaussianXYNBS(), backend = :cpu), h5_format = :mic, kwargs...
        )
        photons(smld, d) = median(e.photons for e in smld.emitters if e.dataset == d)
        quiet = (; verbose = Verbosity.SILENT)

        smld, _ = @test_logs min_level = Logging.Warn analyze(config(paths = [a, b], pixel_size = 0.1); quiet...)
        @test photons(smld, 1) ≈ 1000 rtol = 0.05
        @test photons(smld, 2) ≈ photons(smld, 1) rtol = 0.02
        @test all(==(0.25), smld.camera.gain)              # the first file's
        @test smld.metadata["camera_gain_by_dataset"] == [0.25, 0.5] && smld.metadata["camera_offset_by_dataset"] == [100.0, 100.0]
        analyze(config(paths = [a, b], pixel_size = 0.1); outdir = joinpath(dir, "own"), quiet...)
        record = TOML.parsefile(joinpath(dir, "own", only(readdir(joinpath(dir, "own"))), "config.toml"))["camera"]
        @test record["gain_median"] == 0.25 && record["gain_by_dataset"] == [0.25, 0.5]
        # The first file is left out: its calibration is not used either.
        smld, _ = analyze(config(paths = [a, b], datasets = [2], pixel_size = 0.1); quiet...)
        @test photons(smld, 1) ≈ 1000 rtol = 0.05
        @test all(==(0.5), smld.camera.gain)

        # Each file's gain map is looked at, also when only a later one is wrong, and each file has its own one gain.
        noisy = file("noisy.h5", 2.0)
        _write_mic(noisy, [_movie(1) .* 2 .+ 100]; maps = true, gain = Float32.(2 .* (1 .+ 0.1 .* randn(Xoshiro(5), 40, 48))))
        said = r"dataset 2: the camera's gain map does not fit the images"
        @test_logs (:warn, said) min_level = Logging.Warn analyze(config(paths = [a, noisy], pixel_size = 0.1); quiet...)
        smld, _ = @test_logs min_level = Logging.Warn analyze(config(paths = [a, noisy], pixel_size = 0.1, gain = :uniform); quiet...)
        @test smld.camera.gain == 0.25
        @test smld.metadata["camera_gain_by_dataset"] ≈ [0.25, 0.5] rtol = 0.01
        @test photons(smld, 2) ≈ photons(smld, 1) rtol = 0.02

        # Images passed in memory with the files only to build the camera: one camera for all, and it says what is off.
        stack(gain) = Float32.(_movie(1) .* gain .+ 100)
        @test_logs (:warn, r"b\.h5 holds gain 0\.5") match_mode = :any analyze([stack(4), stack(2)], config(paths = [a, b], pixel_size = 0.1); quiet...)
        # One stack for each file: `datasets` picks its file. Two stacks of one file: the first file stands for all.
        smld, _ = @test_logs min_level = Logging.Warn analyze([stack(4), stack(2)], config(paths = [a, b], datasets = [2], pixel_size = 0.1); quiet...)
        @test photons(smld, 1) ≈ 1000 rtol = 0.05
        smld, _ = @test_logs min_level = Logging.Warn analyze([stack(4), stack(4), stack(2), stack(2)], config(paths = [a, b], datasets = [2], pixel_size = 0.1); quiet...)
        @test photons(smld, 1) ≈ 1000 rtol = 0.05

        # One camera for both files, as in a pipeline: it is used as given, and the second file's photons are said to be off.
        camera = build_camera_from_mic_h5(a; pixel_size = 0.1)
        said = r"camera \(gain 0\.25 electrons per count, offset 100\.0 counts, medians\) is not that .*: b\.h5 holds gain 0\.5, so photons come out 0\.5 times as many as with it\."
        out = joinpath(dir, "out")
        pipeline = AnalysisConfig(config(paths = [a, b]); camera, outdir = out, verbose = Verbosity.SILENT)
        result, _ = @test_logs (:warn, said) match_mode = :any analyze(pipeline)
        @test photons(result.smld, 2) ≈ 0.5 * photons(result.smld, 1) rtol = 0.05
        @test_logs min_level = Logging.Warn analyze(AnalysisConfig(config(path = a); camera, quiet...))

        # The detection step records the camera it used, the run the one it was given.
        half = build_camera_from_mic_h5(b; pixel_size = 0.1)
        @test_logs (:warn, r"in gain and read noise\.") match_mode = :any analyze(AnalysisConfig(config(path = b, camera = half); camera, outdir = out, verbose = Verbosity.SILENT))
        recorded(parts...) = TOML.parsefile(joinpath(out, parts..., "config.toml"))["camera"]
        @test recorded("01_detectfit")["gain_median"] == 0.5
        @test recorded()["gain_median"] == 0.25
        @test recorded()["gain"] == "matrix(40x48)"

        # The offset alone changes the background, not the photons.
        shifted = file("shifted.h5", 4.0; offset = 120.0f0)
        @test_logs min_level = Logging.Warn (:warn, r": shifted\.h5 holds offset 120\.0, so the background comes out 5\.0 photoelectrons per pixel higher than with it\.") analyze(
            AnalysisConfig(config(path = shifted); camera, quiet...)
        )

        # A calibration in the file that cannot be used, or stands for none, is a reason to give a camera: no error, no advice.
        useless = [file("one.h5", 4.0; map_size = (1, 1)), file("sensor.h5", 4.0; map_size = (80, 96)), file("none.h5", 4.0; maps = false)]
        placeholder = joinpath(dir, "placeholder.h5")
        _write_mic(placeholder, [_movie(1) .* 4 .+ 100]; maps = true, gain = 1.0f0, offset = 0.0f0)
        for path in [useless; placeholder]
            result, _ = @test_logs min_level = Logging.Warn analyze(AnalysisConfig(config(path = path); camera, quiet...))
            @test photons(result.smld, 1) ≈ 1000 rtol = 0.05
        end
        # Without a camera such a file is fitted with the first one's calibration, and it says so.
        smld, _ = @test_logs min_level = Logging.Warn (:warn, r"one\.h5 is fitted with the calibration of a\.h5, because its own cannot be used: .*\(1, 1\)") analyze(
            config(paths = [a, useless[1]], pixel_size = 0.1); quiet...
        )
        @test photons(smld, 2) ≈ 1000 rtol = 0.05
        # A pixel of gain 0 is left out, and the file keeps its own calibration; a file without any other pixel does not.
        gains(g) = [i == j == 1 ? 0.0f0 : g for i in 1:40, j in 1:48]
        dead, zeros_only = joinpath(dir, "dead.h5"), joinpath(dir, "zeros.h5")
        _write_mic(dead, [_movie(1) .* 2 .+ 100]; maps = true, gain = gains(2.0f0))
        _write_mic(zeros_only, [_movie(1) .* 4 .+ 100]; maps = true, gain = 0.0f0)
        smld, _ = @test_logs min_level = Logging.Warn (:warn, r"zeros\.h5 is fitted with the calibration of a\.h5, .*: none of its pixels has a usable gain") match_mode = :any analyze(
            config(paths = [a, dead, zeros_only], pixel_size = 0.1); quiet...
        )
        @test all(d -> isapprox(photons(smld, d), 1000; rtol = 0.05), 1:3)
        smld, _ = analyze(config(path = dead, pixel_size = 0.1); quiet...)
        @test photons(smld, 1) ≈ 1000 rtol = 0.05

        # Files of another field cannot share a result, which is said before the first fit.
        for c in (file("c.h5", 2.0; ny = 44), file("d.h5", 2.0; ny = 44, maps = false))
            out = joinpath(dir, "never")
            @test_throws r"the images of .*[cd]\.h5 are 44 x 48 pixels \(height x width\), those of .*a\.h5 40 x 48" analyze(config(paths = [a, c], pixel_size = 0.1); outdir = out, quiet...)
            @test !ispath(out)
        end
    end
end
