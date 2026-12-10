using SMLMAnalysis
using Test

# SMLMAnalysis's own use of SMLMio's MIC readers: how DetectFit turns a file into image
# stacks and a camera. The readers themselves (layouts, tags, calibration maps) are tested
# in SMLMio. Arrays are non-square (ny = 5, nx = 7), content 100y + x, so a swapped axis
# shows in the shape and the values.

const _NY, _NX = 5, 7
_stack(nf; add = 0.0f0) = Float32[100y + x + 1000f + add for y in 1:_NY, x in 1:_NX, f in 1:nf]

# blocks: [y, x, frame] arrays or [y, x] matrices (a one-frame block stored as 2-D),
# written tagged with their layout; maps: write the three calibration maps.
function _write_mic(path, blocks; maps = false)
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
            cg["CCDOffset"] = fill(100.0f0, _NY, _NX)
            cg["CCDVar"] = fill(4.0f0, _NY, _NX)
            cg["Gain"] = fill(2.0f0, _NY, _NX)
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
