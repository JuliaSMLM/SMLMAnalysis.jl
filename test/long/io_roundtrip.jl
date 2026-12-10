using SMLMAnalysis
using SMLMFrameConnection
using SMLMDriftCorrection
using GaussMLE
using Test
using Random
using TOML
using Statistics

@testset "SMLD HDF5 round-trip" begin
    # Locks the σ_xy regression: save_smld/load_smld must preserve every
    # emitter field, including the position covariance σ_xy that the
    # GaussianXYNBS → Emitter2DFitSigma path carries. This bug survived
    # because the prior tests only constructed types, never round-tripped.
    cam = IdealCamera(8, 8, 0.1)
    T = Float64

    mktempdir() do dir
        # Emitter2DFitSigma (16 fields) — the primary GaussianXYNBS output.
        es = [
            GaussMLE.Emitter2DFitSigma{T}(
                0.1i, 0.2i, 1000.0 + i, 5.0, 0.13,     # x, y, photons, bg, σ
                0.01, 0.012, 0.003, 20.0, 0.5, 0.002,  # σ_x, σ_y, σ_xy, σ_photons, σ_bg, σ_σ
                0.4, i, 1, 0, i
            )                        # pvalue, frame, dataset, track_id, id
                for i in 1:5
        ]
        smld = SMLMAnalysis.BasicSMLD(es, cam, 10, 1, Dict{String, Any}())
        path = joinpath(dir, "sigma.h5")
        save_smld(path, smld)
        loaded = load_smld(path)

        @test length(loaded.emitters) == 5
        @test eltype(loaded.emitters) <: GaussMLE.Emitter2DFitSigma
        for (a, b) in zip(smld.emitters, loaded.emitters)
            for f in fieldnames(GaussMLE.Emitter2DFitSigma)
                @test getfield(a, f) ≈ getfield(b, f)
            end
        end
        @test loaded.emitters[3].σ_xy ≈ 0.003   # the field that used to vanish

        # Emitter2DFitSigmaXY (18 fields) — GaussianXYNBSXSY output.
        exy = [
            GaussMLE.Emitter2DFitSigmaXY{T}(
                0.1i, 0.2i, 1000.0 + i, 5.0, 0.13, 0.14, # x, y, photons, bg, σx, σy
                0.01, 0.012, 0.003, 20.0, 0.5,           # σ_x, σ_y, σ_xy, σ_photons, σ_bg
                0.002, 0.0021, 0.4, i, 1, 0, i
            )          # σ_σx, σ_σy, pvalue, frame, dataset, track_id, id
                for i in 1:4
        ]
        smld_xy = SMLMAnalysis.BasicSMLD(exy, cam, 10, 1, Dict{String, Any}())
        pxy = joinpath(dir, "sigmaxy.h5")
        save_smld(pxy, smld_xy)
        loaded_xy = load_smld(pxy)

        @test length(loaded_xy.emitters) == 4
        @test eltype(loaded_xy.emitters) <: GaussMLE.Emitter2DFitSigmaXY
        for (a, b) in zip(smld_xy.emitters, loaded_xy.emitters)
            for f in fieldnames(GaussMLE.Emitter2DFitSigmaXY)
                @test getfield(a, f) ≈ getfield(b, f)
            end
        end
        @test loaded_xy.emitters[2].σ_xy ≈ 0.003

        # Schema validation: a valid HDF5 file that isn't an SMLD fails with a
        # friendly ErrorException, not a raw KeyError deep in the read.
        bogus = joinpath(dir, "bogus.h5")
        SMLMAnalysis.HDF5.h5open(bogus, "w") do f
            f["junk"] = 1
        end
        @test_throws ErrorException load_smld(bogus)
    end
end

@testset "step checkpoint is versioned HDF5" begin
    # _save_step_smld writes through save_smld; load_smld must read it back unchanged.
    cam = IdealCamera(16, 16, 0.1)
    em = [
        SMLMAnalysis.Emitter2DFit{Float64}(
            0.1i, 0.2i, 1000.0 + i, 5.0, 0.01, 0.012, 20.0, 0.5;
            frame = i, dataset = 1 + (i % 2)
        ) for i in 1:6
    ]
    smld = SMLMAnalysis.BasicSMLD(em, cam, 6, 2, Dict{String, Any}())
    dm = SMLMDriftCorrection.LegendrePolynomial(smld; degree = 2)
    # a second intra model with its own, shorter frame count: the file must keep both
    dm.intra[2] = SMLMDriftCorrection.IntraLegendre(2, 3; degree = 2)
    mktempdir() do dir
        p = SMLMAnalysis._save_step_smld(
            joinpath(dir, "03_driftcorrect"), smld;
            filename = "smld_corrected.h5", drift_model = dm
        )
        @test p == joinpath(dir, "03_driftcorrect", "smld_corrected.h5") && isfile(p)
        s2 = load_smld(p)
        @test s2.emitters isa Vector{SMLMAnalysis.Emitter2DFit{Float64}}
        @test all(
            getfield(a, f) == getfield(b, f) for (a, b) in zip(em, s2.emitters)
                for f in fieldnames(SMLMAnalysis.Emitter2DFit{Float64})
        )
        @test (s2.n_frames, s2.n_datasets) == (6, 2)
        @test s2.camera.pixel_edges_x == cam.pixel_edges_x
        @test s2.metadata["drift_correction"]["model_type"] == "LegendrePolynomial"
        # each intra model's own frame count is kept, not only the first one's
        @test s2.metadata["drift_correction"]["intra_n_frames"] == [6, 3]
        @test s2.metadata["drift_correction"]["n_frames"] == 6
        # loaded and saved again: the header entries are this save's, not copies of the
        # first file's (load_smld reads user metadata first, save_smld skips these keys)
        s2.metadata["save_timestamp"] = "stale"
        delete!(s2.metadata, "drift_correction")  # a Dict; save_smld would warn and skip it
        p3 = save_smld(joinpath(dir, "resaved.h5"), s2)
        s3 = load_smld(p3)
        @test s3.metadata["save_timestamp"] != "stale"
        @test s3.metadata["smld_format_version"] == SMLMAnalysis.SMLD_FORMAT_VERSION
        SMLMAnalysis.HDF5.h5open(p3, "r") do f
            @test !haskey(f["user_metadata"], "save_timestamp")
            @test !haskey(f["user_metadata"], "smld_format_version")
            # compression still applied to the emitter columns (HDF5's deflate keyword)
            @test any(
                flt -> flt isa SMLMAnalysis.HDF5.Filters.Deflate,
                SMLMAnalysis.HDF5.get_create_properties(f["emitters/x"]).filters
            )
        end
        @test SMLMAnalysis._save_step_smld(nothing, smld; filename = "x.h5") === nothing
    end
end

@testset "TOML provenance is valid" begin
    # Upstream field names outside TOML's bare-key set (DriftConfig.σ_loc) must be
    # written as quoted keys, or config.toml fails to parse.
    let io = IOBuffer()
        SMLMAnalysis._write_config_fields!(io, DriftConfig())
        parsed = TOML.parse(String(take!(io)))
        @test haskey(parsed, "σ_loc")
    end
    # Provenance files are named .toml and must parse back. The hand-rolled
    # serializer used to emit invalid TOML for tuples ((500.0, Inf)), ranges
    # (1:19), symbol vectors ([:red, :blue]), and unescaped strings. _toml_value
    # fixes every scalar-emit point; assert the round-trip actually works.
    mktempdir() do dir
        # FilterConfig: photons/precision are Tuple{Float64,Float64}; Inf must
        # serialize as TOML `inf`. FilterConfig has no nested-config fields, so
        # every value sits at the root table.
        cfg = FilterConfig(photons = (500.0, Inf), precision = (0.0, 0.02))
        SMLMAnalysis._save_config!(dir, cfg)
        parsed = TOML.parsefile(joinpath(dir, "config.toml"))   # throws if invalid TOML
        @test parsed["type"] == "FilterConfig"
        @test parsed["photons"][1] == 500.0
        @test isinf(parsed["photons"][2])        # `inf` parses back to Inf::Float64
        @test parsed["precision"] == [0.0, 0.02]

        # DetectFitConfig.datasets is an AbstractVector{Int}; a UnitRange (1:19)
        # used to emit the bare, invalid `datasets = 1:19`. It must now parse.
        cfg2 = DetectFitConfig(datasets = 1:19)
        SMLMAnalysis._save_config!(dir, cfg2)
        @test TOML.parsefile(joinpath(dir, "config.toml")) isa AbstractDict  # no parse error

        # _toml_value unit behavior for the hard scalar types.
        @test SMLMAnalysis._toml_value(1:19) == "\"1:19\""       # range -> quoted, not materialized
        @test SMLMAnalysis._toml_value((500.0, Inf)) == "[500.0, inf]"
        @test SMLMAnalysis._toml_value([:red, :blue]) == "[\"red\", \"blue\"]"
        @test SMLMAnalysis._toml_value(true) == "true"

        # String escaping: embedded quote, backslash, and newline survive a
        # write -> TOML.parse round-trip (the old String branch escaped nothing).
        s = "he said \"hi\"\\\n done"
        open(joinpath(dir, "esc.toml"), "w") do io
            println(io, "s = $(SMLMAnalysis._toml_value(s))")
        end
        @test TOML.parsefile(joinpath(dir, "esc.toml"))["s"] == s

        # info.toml: a `nothing` field is OMITTED (as in config.toml), never written
        # as the string "nothing" — otherwise a key's TOML type flips between runs.
        info = (; n_after = 3, p2_estimate = nothing, field_mode = :gaussian)
        SMLMAnalysis._save_info!(dir, info)
        parsed_info = TOML.parsefile(joinpath(dir, "info.toml"))
        @test parsed_info["n_after"] == 3
        @test parsed_info["field_mode"] == "gaussian"
        @test !haskey(parsed_info, "p2_estimate")
    end
end

@testset "atomic saves refuse a directory destination" begin
    # save_smld goes through _replace_atomically: temp file + rename(2). rename
    # fails on a directory destination rather than deleting it (and everything
    # inside it), so it must throw and leave the directory intact. The exception
    # type differs by Julia version, so only a throw is asserted.
    cam = IdealCamera(8, 8, 0.1)
    T = Float64
    es = [
        SMLMAnalysis.Emitter2DFit{T}(0.1i, 0.2i, 1000.0 + i, 5.0, 0.01, 0.012, 20.0, 0.5, 0.4, i, 1, 0, i)
            for i in 1:3
    ]
    smld = SMLMAnalysis.BasicSMLD(es, cam, 10, 1, Dict{String, Any}())

    mktempdir() do dir
        # save_smld: destination is a directory, not a file.
        target = joinpath(dir, "out.h5")
        mkdir(target)
        inner = joinpath(target, "keepme.txt")
        write(inner, "do not delete me")

        @test_throws Exception save_smld(target, smld)
        @test isdir(target)
        @test isfile(inner)
        @test read(inner, String) == "do not delete me"
        @test isempty(filter(f -> f != "keepme.txt", readdir(target)))

        # A normal save (no pre-existing directory) still works and leaves no
        # stray temp files behind.
        good = joinpath(dir, "good.h5")
        save_smld(good, smld)
        @test isfile(good)
        @test isempty(filter(f -> f ∉ ("out.h5", "good.h5"), readdir(dir)))
    end

    # Race: a directory appears at the destination after the isdir pre-check.
    # rename(2) itself must refuse it (never a recursive delete), and the temp
    # must be cleaned up. This is the property the pre-check cannot prove.
    mktempdir() do dir
        p = joinpath(dir, "out.h5")
        @test_throws Exception SMLMAnalysis._replace_atomically(p) do tmp
            write(tmp, "x")
            mkdir(p)
            write(joinpath(p, "keep"), "k")
        end
        @test read(joinpath(p, "keep"), String) == "k"
        @test readdir(dir) == ["out.h5"]
    end

    # The writer's temp path lives in a directory only we can enter (POSIX), so
    # no other user sharing the destination directory can pre-place a symlink at it.
    if !Sys.iswindows()
        mktempdir() do dir
            p = joinpath(dir, "out.txt")
            SMLMAnalysis._replace_atomically(p) do tmp
                @test dirname(tmp) != dir
                @test dirname(dirname(tmp)) == dir
                @test filemode(dirname(tmp)) & 0o777 == 0o700
                @test !ispath(tmp)
                write(tmp, "x")
            end
            @test read(p, String) == "x"
            @test readdir(dir) == ["out.txt"]
        end
    end

    # A failing writer leaves no temp behind and never touches the destination.
    mktempdir() do dir
        p = joinpath(dir, "out.h5")
        @test_throws ErrorException SMLMAnalysis._replace_atomically(tmp -> error("boom"), p)
        @test !ispath(p)
        @test isempty(readdir(dir))

        write(p, "old content")
        @test_throws ErrorException SMLMAnalysis._replace_atomically(p) do tmp
            write(tmp, "partial")
            error("boom")
        end
        @test read(p, String) == "old content"
        @test readdir(dir) == ["out.h5"]
    end

    if !Sys.iswindows()
        # A symlink destination is replaced as a directory entry, not written through.
        mktempdir() do dir
            target = joinpath(dir, "target.h5")
            write(target, "target content")
            link = joinpath(dir, "link.h5")
            symlink(target, link)
            save_smld(link, smld)
            @test !islink(link)
            @test isfile(link)
            @test length(load_smld(link).emitters) == 3
            @test read(target, String) == "target content"
        end

        # The saved file's mode follows the umask, as a direct create would
        # (not the 0600 a mktemp-created temp would carry over).
        mktempdir() do dir
            p = joinpath(dir, "mode.h5")
            mask = UInt32(0o022)
            old = ccall(:umask, UInt32, (UInt32,), mask)
            try
                save_smld(p, smld)
            finally
                ccall(:umask, UInt32, (UInt32,), old)
            end
            @test filemode(p) & 0o777 == 0o666 & ~mask
        end
    end
end

# ============================================================
# Image layout (lab decision 0040), end to end: the unit tests of the readers and of the
# dimension_order rule are SMLMio's (its test/test_h5_readers.jl).
# ============================================================

# Minimal MIC file writer: block is [y, x, frame]; legacy MATLAB files store [x, y].
function _write_mic_spot(path, block, maps; legacy, writer = nothing)
    H5 = SMLMAnalysis.HDF5
    st(a) = legacy ? (ndims(a) == 2 ? permutedims(a) : permutedims(a, (2, 1, 3))) : a
    return H5.h5open(path, "w") do f
        md = H5.create_group(f, "Metadata")
        H5.attrs(md)["Version"] = "SEQv2"
        writer === nothing || (H5.attrs(md)["Writer"] = writer)
        g = H5.create_group(f, "Channel01/Zposition001/Data0001")
        g["Data0001"] = round.(UInt16, st(block))
        cg = H5.create_group(f, "Calibration")
        cg["CCDOffset"] = st(maps.offset)
        cg["CCDVar"] = st(maps.variance)
        cg["Gain"] = st(maps.gain)
    end
end

@testset "detectfit from a legacy MIC file and a SEQv2-writer file agree" begin
    # One bright Gaussian spot at pixel (row r, col c) of a non-square frame, written once
    # as legacy MATLAB [x, y] and once as the Julia writer's [y, x]. Both must localize at
    # x = (c - 0.5) Δ, y = (r - 0.5) Δ (pixel [1, 1] center at (0.5Δ, 0.5Δ), pixels.md).
    ny, nx, nf, Δ = 24, 40, 6, 0.1
    r, c = 8, 29
    σpx = 0.13 / Δ
    frame = Float32[
        100 + 3000 * exp(-((y - r)^2 + (x - c)^2) / (2σpx^2)) for y in 1:ny, x in 1:nx
    ]
    block = repeat(frame; outer = (1, 1, nf))
    maps = (
        offset = fill(100.0f0, ny, nx),
        variance = fill(4.0f0, ny, nx),
        gain = fill(1.0f0, ny, nx),
    )
    mktempdir() do dir
        locs = map(
            (
                (legacy = true, writer = nothing),
                (legacy = false, writer = "MicroscopeSeqSR 0.1.0-DEV"),
            )
        ) do kw
            path = joinpath(dir, "spot_$(kw.legacy).h5")
            _write_mic_spot(path, block, maps; kw...)
            cfg = DetectFitConfig(
                boxer = BoxerConfig(boxsize = 7, psf_sigma = 0.13, backend = :cpu),
                fitter = GaussMLEConfig(psf_model = GaussianXYNBS(), backend = :cpu),
                path = path, pixel_size = Δ,
            )
            smld, _ = analyze(nothing, cfg; verbose = Verbosity.SILENT)
            @test length(smld.emitters) >= nf
            smld.emitters
        end
        for es in locs
            @test all(abs(e.x - (c - 0.5) * Δ) < 0.02 for e in es)
            @test all(abs(e.y - (r - 0.5) * Δ) < 0.02 for e in es)
        end
        @test length(locs[1]) == length(locs[2])
        @test locs[1][1].x ≈ locs[2][1].x atol = 1.0e-4
        @test locs[1][1].y ≈ locs[2][1].y atol = 1.0e-4
    end
end

@testset "detectfit fits a one-frame MIC block stored as a 2-D dataset" begin
    # load_mic_h5_block returns such a block as a Matrix; DetectFit's source loader hands it
    # on as a one-frame [y, x, frame] stack, like every other block, and the fit finds the spot.
    ny, nx, nf, Δ = 24, 40, 3, 0.1
    r, c = 8, 29
    σpx = 0.13 / Δ
    frame = Float32[
        100 + 3000 * exp(-((y - r)^2 + (x - c)^2) / (2σpx^2)) for y in 1:ny, x in 1:nx
    ]
    H5 = SMLMAnalysis.HDF5
    mktempdir() do dir
        path = joinpath(dir, "twod_block.h5")
        H5.h5open(path, "w") do f
            md = H5.create_group(f, "Metadata")
            H5.attrs(md)["Version"] = "SEQv2"
            H5.attrs(md)["Writer"] = "MicroscopeSeqSR 0.1.0-DEV"
            g1 = H5.create_group(f, "Channel01/Zposition001/Data0001")
            g1["Data0001"] = round.(UInt16, frame)                              # 2-D: one frame
            g2 = H5.create_group(f, "Channel01/Zposition001/Data0002")
            g2["Data0002"] = round.(UInt16, repeat(frame; outer = (1, 1, nf)))  # 3-D
            cg = H5.create_group(f, "Calibration")
            cg["CCDOffset"] = fill(100.0f0, ny, nx)
            cg["CCDVar"] = fill(4.0f0, ny, nx)
            cg["Gain"] = fill(1.0f0, ny, nx)
        end
        cfg = DetectFitConfig(
            boxer = BoxerConfig(boxsize = 7, psf_sigma = 0.13, backend = :cpu),
            fitter = GaussMLEConfig(psf_model = GaussianXYNBS(), backend = :cpu),
            path = path, pixel_size = Δ,
        )
        @test size(SMLMAnalysis._load_source((path = path, block = 1, format = :mic), Verbosity.SILENT)) ==
            (ny, nx, 1)
        # load_mic_h5_info warns that it cannot count the 2-D block's frames
        smld, _ = analyze(nothing, cfg; verbose = Verbosity.SILENT)
        from_2d = [e for e in smld.emitters if e.dataset == 1]
        @test length(from_2d) == 1
        @test abs(only(from_2d).x - (c - 0.5) * Δ) < 0.02
        @test abs(only(from_2d).y - (r - 0.5) * Δ) < 0.02
        @test count(e -> e.dataset == 2, smld.emitters) == nf
    end
end
