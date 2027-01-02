# HDF5 I/O for BasicSMLD
# Native Julia format for SMLD serialization
#
# Supports emitter types from SMLMCore and GaussMLE:
# - Emitter2DFit (standard 2D)
# - Emitter3DFit (standard 3D)
# - Emitter2DFitSigma (GaussMLE: isotropic fitted σ)
# - Emitter2DFitSigmaXY (GaussMLE: anisotropic fitted σx, σy)
# - Emitter2DFitGaussMLE, Emitter3DFitGaussMLE (GaussMLE: fixed width; 3D)
# - Emitter3DFitJoint (GaussMLE: 3D from two images, with the background of the second)

const SMLD_FORMAT_VERSION = "1.3"  # v1.3: polygon / CellPolygon user metadata (edge-classify geometry); v1.2: Added σ_xy position covariance (round-trips Emitter2DFit/Sigma/SigmaXY); v1.1: PSF width fields
# A 1.3 file may also hold drift_correction/intra_n_frames (since SMLMAnalysis 0.3.0); readers
# that do not know it ignore it, so it needs no new version. So do emitters/bg2 and emitters/sigma_bg2.

# metadata entries load_smld fills from a file's header; save_smld does not copy them
const _LOADED_HEADER_KEYS = ("smld_format_version", "saved_package_version", "save_timestamp")

# Under Checkpoint.END the pipeline watches the last checkpoint-writing step: if that
# step saves nothing into the run's output folder, the pipeline saves its output itself
# (see _run_pipeline). save_smld reports each file it writes to every recorder in scope,
# so a pipeline run nested inside a watched step still counts for the outer run.
struct _CheckpointRecorder
    root::String                  # the run's outdir, as a real path
    saved::Threads.Atomic{Bool}   # set when a save lands inside root
end
_CheckpointRecorder(outdir::String) = _CheckpointRecorder(realpath(outdir), Threads.Atomic{Bool}(false))

# Active recorders, outermost first.
const _CHECKPOINT_RECORDERS = ScopedValue{Tuple{Vararg{_CheckpointRecorder}}}(())

function _note_checkpoint_saved(filepath::String)
    recorders = _CHECKPOINT_RECORDERS[]
    isempty(recorders) && return nothing
    path = realpath(filepath)
    for rec in recorders
        startswith(path, joinpath(rec.root, "")) && (rec.saved[] = true)
    end
    return nothing
end

# Version stamped into saved files ("unknown" if the module has no project version)
function _get_package_version()
    v = pkgversion(@__MODULE__)
    return v === nothing ? "unknown" : string(v)
end

"""
    save_smld(filepath::String, smld::BasicSMLD;
              source_file::Union{String,Nothing}=nothing,
              drift_model=nothing,
              compression::Int=3)

Save BasicSMLD to HDF5 file with full metadata for reproducibility.

Supports all emitter types including GaussMLE types with fitted PSF widths:
- Emitter2DFitSigma: saves fitted σ (isotropic PSF width)
- Emitter2DFitSigmaXY: saves fitted σx, σy (anisotropic PSF widths)

# Arguments
- `filepath`: Output .h5 file path
- `smld`: BasicSMLD object to save
- `source_file`: Original data file path (for provenance tracking)
- `drift_model`: Optional drift correction model (LegendrePolynomial, etc.)
- `compression`: HDF5 compression level 0-9 (default: 3)

# File Structure
```
/metadata           - Format version, package info, timestamps
/emitters           - Columnar emitter data (x, y, z, photons, psf_sigma_x, etc.)
/camera             - Camera type and calibration
/drift_correction   - Drift model coefficients (if provided)
/provenance         - Source file info
/user_metadata      - smld.metadata values: strings, numbers, numeric/string arrays,
                      polygons (Vector{NTuple{2,Float64}}) and Vector{CellPolygon}
                      (edge-classify geometry); other types are skipped with a warning.
                      The entries load_smld takes from a file's header
                      (smld_format_version, saved_package_version, save_timestamp)
                      are not copied: this save writes its own.
```

# Example
```julia
save_smld("results.h5", smld; source_file="/data/experiment.h5", drift_model=dm)
```
"""
function save_smld(
        filepath::String, smld::BasicSMLD{T, E};
        source_file::Union{String, Nothing} = nothing,
        drift_model = nothing,
        compression::Int = 3
    ) where {T, E}

    n = length(smld.emitters)
    # Derive type + dimensionality from the concrete first emitter, not the SMLD's E
    # type parameter: the pipeline can hand us a BasicSMLD{T,AbstractEmitter} whose E
    # would otherwise mislabel the file and silently drop fields on reload. `:z`
    # detection also covers Emitter3DFitGaussMLE, which is not <: Emitter3DFit.
    ET = n > 0 ? typeof(smld.emitters[1]) : E
    # BasicSMLD's T comes from the camera, which can differ from the fits' precision.
    # A custom emitter's first type parameter may be an unrelated numeric tag.
    element_type = T
    if isconcretetype(ET)
        parameter = isempty(ET.parameters) ? nothing : ET.parameters[1]
        coordinate_type = hasfield(ET, :x) ? fieldtype(ET, :x) : nothing
        if coordinate_type isa Type && coordinate_type <: Number && isconcretetype(coordinate_type)
            element_type = coordinate_type
        elseif parameter isa Type && parameter <: Number && isconcretetype(parameter)
            element_type = parameter
        end
    end
    is_3d = n > 0 ? hasproperty(smld.emitters[1], :z) : (E <: Emitter3DFit)
    emitter_type_name = string(nameof(ET))

    # Detect emitter type features
    has_sigma = n > 0 && hasproperty(smld.emitters[1], :σ)      # Emitter2DFitSigma
    has_sigma_xy = n > 0 && hasproperty(smld.emitters[1], :σx)  # Emitter2DFitSigmaXY
    has_pvalue = n > 0 && hasproperty(smld.emitters[1], :pvalue)

    # Atomic write: build the file at a unique sibling temp path, then rename(2) it
    # over the target (see _replace_atomically). A crash mid-write leaves the existing
    # (resumable) file untouched instead of a half-truncated one.
    _replace_atomically(filepath) do tmp
        h5open(tmp, "w") do fid
            # === /metadata group ===
            meta = create_group(fid, "metadata")
            meta["format_version"] = SMLD_FORMAT_VERSION
            meta["package_name"] = "SMLMAnalysis"
            meta["package_version"] = _get_package_version()
            meta["emitter_type"] = emitter_type_name
            meta["element_type"] = string(element_type)
            meta["is_3d"] = is_3d
            meta["has_psf_sigma"] = has_sigma
            meta["has_psf_sigma_xy"] = has_sigma_xy
            meta["has_pvalue"] = has_pvalue
            meta["save_timestamp"] = Dates.format(now(), "yyyy-mm-ddTHH:MM:SS")
            meta["n_frames"] = smld.n_frames
            meta["n_datasets"] = smld.n_datasets
            meta["n_emitters"] = n

            # === /emitters group ===
            em = create_group(fid, "emitters")

            if n > 0
                # Core fields (all emitter types)
                x = [e.x for e in smld.emitters]
                y = [e.y for e in smld.emitters]
                photons = [e.photons for e in smld.emitters]
                bg = [e.bg for e in smld.emitters]
                σ_x = [e.σ_x for e in smld.emitters]
                σ_y = [e.σ_y for e in smld.emitters]
                σ_photons = [e.σ_photons for e in smld.emitters]
                σ_bg = [e.σ_bg for e in smld.emitters]
                frame = Int32[e.frame for e in smld.emitters]
                dataset = Int32[e.dataset for e in smld.emitters]
                track_id = Int32[e.track_id for e in smld.emitters]
                id = Int32[e.id for e in smld.emitters]

                # Write core fields
                em["x", deflate = compression] = x
                em["y", deflate = compression] = y
                em["photons", deflate = compression] = photons
                em["bg", deflate = compression] = bg
                em["sigma_x", deflate = compression] = σ_x
                em["sigma_y", deflate = compression] = σ_y
                em["sigma_photons", deflate = compression] = σ_photons
                em["sigma_bg", deflate = compression] = σ_bg
                em["frame", deflate = compression] = frame
                em["dataset", deflate = compression] = dataset
                em["track_id", deflate = compression] = track_id
                em["id", deflate = compression] = id

                # Position covariance σ_xy (present on Emitter2DFit / Emitter2DFitSigma / SigmaXY)
                if hasproperty(smld.emitters[1], :σ_xy)
                    em["sigma_xy", deflate = compression] = [e.σ_xy for e in smld.emitters]
                end

                # 3D fields
                if is_3d
                    z = [e.z for e in smld.emitters]
                    σ_z = [e.σ_z for e in smld.emitters]
                    em["z", deflate = compression] = z
                    em["sigma_z", deflate = compression] = σ_z
                    # Off-diagonal position covariances (present on 3D fit types)
                    if hasproperty(smld.emitters[1], :σ_xz)
                        em["sigma_xz", deflate = compression] = [e.σ_xz for e in smld.emitters]
                        em["sigma_yz", deflate = compression] = [e.σ_yz for e in smld.emitters]
                    end
                end

                # GaussMLE Emitter2DFitSigma fields (isotropic PSF)
                if has_sigma
                    psf_sigma = [e.σ for e in smld.emitters]
                    em["psf_sigma", deflate = compression] = psf_sigma

                    if hasproperty(smld.emitters[1], :σ_σ)
                        σ_sigma = [e.σ_σ for e in smld.emitters]
                        em["sigma_psf_sigma", deflate = compression] = σ_sigma
                    end
                end

                # GaussMLE Emitter2DFitSigmaXY fields (anisotropic PSF)
                if has_sigma_xy
                    psf_sigma_x = [e.σx for e in smld.emitters]
                    psf_sigma_y = [e.σy for e in smld.emitters]
                    em["psf_sigma_x", deflate = compression] = psf_sigma_x
                    em["psf_sigma_y", deflate = compression] = psf_sigma_y

                    if hasproperty(smld.emitters[1], :σ_σx)
                        σ_sigma_x = [e.σ_σx for e in smld.emitters]
                        σ_sigma_y = [e.σ_σy for e in smld.emitters]
                        em["sigma_psf_sigma_x", deflate = compression] = σ_sigma_x
                        em["sigma_psf_sigma_y", deflate = compression] = σ_sigma_y
                    end
                end

                # p-value (GaussMLE emitters)
                if has_pvalue
                    pvalue = [e.pvalue for e in smld.emitters]
                    em["pvalue", deflate = compression] = pvalue
                end

                # Background of the second view (Emitter3DFitJoint)
                if hasproperty(smld.emitters[1], :bg2)
                    em["bg2", deflate = compression] = [e.bg2 for e in smld.emitters]
                    em["sigma_bg2", deflate = compression] = [e.σ_bg2 for e in smld.emitters]
                end
            end

            # === /camera group ===
            cam = create_group(fid, "camera")
            camera = smld.camera

            cam["type"] = camera isa IdealCamera ? "IdealCamera" : "SCMOSCamera"
            cam["pixel_edges_x", deflate = compression] = collect(camera.pixel_edges_x)
            cam["pixel_edges_y", deflate = compression] = collect(camera.pixel_edges_y)

            if camera isa SCMOSCamera
                # Store calibration data (handle scalars vs arrays)
                if camera.offset isa AbstractArray
                    cam["offset", deflate = compression] = collect(camera.offset)
                else
                    cam["offset"] = camera.offset
                end
                if camera.gain isa AbstractArray
                    cam["gain", deflate = compression] = collect(camera.gain)
                else
                    cam["gain"] = camera.gain
                end
                if camera.readnoise isa AbstractArray
                    cam["readnoise", deflate = compression] = collect(camera.readnoise)
                else
                    cam["readnoise"] = camera.readnoise
                end
                if camera.qe isa AbstractArray
                    cam["qe", deflate = compression] = collect(camera.qe)
                else
                    cam["qe"] = camera.qe
                end
            end

            # === /provenance group ===
            prov = create_group(fid, "provenance")
            if source_file !== nothing
                prov["source_file"] = source_file
            end

            # === /drift_correction group (optional) ===
            if drift_model !== nothing
                dc = create_group(fid, "drift_correction")
                _save_drift_model!(dc, drift_model, compression)
            end

            # === /user_metadata group ===
            if !isempty(smld.metadata)
                user_meta = create_group(fid, "user_metadata")
                for (key, value) in smld.metadata
                    # Entries load_smld fills from a file's header: a result loaded and saved
                    # again gets new ones from this save, not copies of the old file's.
                    key in _LOADED_HEADER_KEYS && continue
                    if value isa AbstractVector{NTuple{2, Float64}}
                        _write_polygon!(user_meta, key, value)
                    elseif value isa AbstractVector{SMLMClustering.CellPolygon}
                        _write_cellpolygons!(user_meta, key, value)
                    elseif value isa Union{String, Number, AbstractArray{<:Number}} ||
                            value isa AbstractArray{<:String}
                        towrite = value isa AbstractArray{<:String} ? collect(value) : value
                        try
                            user_meta[key] = towrite
                        catch err
                            err isa InterruptException && rethrow()
                            @warn "save_smld: dropping user metadata key \"$key\" — HDF5 write failed" exception = err
                        end
                    else
                        # Unsupported type: warn rather than silently drop, so the loss is visible.
                        @warn "save_smld: skipping user metadata key \"$key\"::$(typeof(value)) — not an HDF5-serializable type"
                    end
                end
            end
        end
    end
    _note_checkpoint_saved(filepath)
    return filepath
end

"""
    _save_drift_model!(group, dm::LegendrePolynomial, compression)

Save LegendrePolynomial drift model to HDF5 group.
"""
function _save_drift_model!(group, dm, compression::Int)
    # Generic handling - store type name
    group["model_type"] = string(typeof(dm).name.name)

    # Check for LegendrePolynomial-like structure
    return if hasproperty(dm, :ndatasets) && hasproperty(dm, :intra) && hasproperty(dm, :inter)
        group["ndatasets"] = dm.ndatasets

        # Get parameters from first intra model
        if !isempty(dm.intra)
            first_intra = dm.intra[1]
            group["ndims"] = first_intra.ndims
            if !isempty(first_intra.dm)
                group["degree"] = first_intra.dm[1].degree
                group["n_frames"] = first_intra.dm[1].n_frames
            end
        end

        # Store intra coefficients: (ndatasets, ndims, degree)
        ndatasets = dm.ndatasets
        ndims = dm.intra[1].ndims
        degree = dm.intra[1].dm[1].degree

        # Each intra model's own frame count. SMLMDriftCorrection releases so far give every
        # model the same count (the n_frames entry above); this keeps models whose counts differ.
        group["intra_n_frames"] = [intra.dm[1].n_frames for intra in dm.intra]

        intra_coeffs = zeros(ndatasets, ndims, degree)
        for d in 1:ndatasets
            for dim in 1:ndims
                intra_coeffs[d, dim, :] = dm.intra[d].dm[dim].coefficients
            end
        end
        group["intra_coefficients", deflate = compression] = intra_coeffs

        # Store inter shifts: (ndatasets, ndims)
        inter_shifts = zeros(ndatasets, ndims)
        for d in 1:ndatasets
            for dim in 1:ndims
                inter_shifts[d, dim] = dm.inter[d].dm[dim]
            end
        end
        group["inter_shifts", deflate = compression] = inter_shifts
    end
end

# ------------------------------------------------------------
# Polygon user metadata (v1.3): edge-classify geometry. Each value is tagged with a
# `kind` attribute so load_smld rebuilds the exact Julia type.
#   "polygon"      — Vector{NTuple{2,Float64}} as an N×2 Float64 dataset
#   "cellpolygons" — Vector{CellPolygon} as a group of flat arrays: `outer` (M×2) with
#                    `outer_offsets` (n_cells+1, 0-based), `hole_vertices` (K×2) with
#                    `hole_offsets` (n_holes+1, 0-based), and `hole_cell` (n_holes, 1-based)
# ------------------------------------------------------------
_polygon_matrix(p) = Float64[v[j] for v in p, j in 1:2]
_matrix_polygon(m::AbstractMatrix) = NTuple{2, Float64}[(Float64(m[i, 1]), Float64(m[i, 2])) for i in axes(m, 1)]
_offsets(lengths) = cumsum(vcat(0, collect(Int, lengths)))

function _write_polygon!(parent, key::String, poly)
    parent[key] = _polygon_matrix(poly)
    return HDF5.attributes(parent[key])["kind"] = "polygon"
end

function _write_cellpolygons!(parent, key::String, cells)
    g = create_group(parent, key)
    HDF5.attributes(g)["kind"] = "cellpolygons"
    holes = [h for c in cells for h in c.holes]
    g["outer"] = _polygon_matrix([v for c in cells for v in c.outer])
    g["outer_offsets"] = _offsets(length(c.outer) for c in cells)
    g["hole_vertices"] = _polygon_matrix([v for h in holes for v in h])
    g["hole_offsets"] = _offsets(length(h) for h in holes)
    return g["hole_cell"] = Int[i for (i, c) in enumerate(cells) for _ in c.holes]
end

function _read_cellpolygons(g)
    outer = _matrix_polygon(read(g["outer"]))
    oo = read(g["outer_offsets"])
    hv = _matrix_polygon(read(g["hole_vertices"]))
    ho = read(g["hole_offsets"])
    hc = read(g["hole_cell"])
    cells = [
        SMLMClustering.CellPolygon(outer[(oo[i] + 1):oo[i + 1]], Vector{NTuple{2, Float64}}[])
            for i in 1:(length(oo) - 1)
    ]
    for k in eachindex(hc)
        push!(cells[hc[k]].holes, hv[(ho[k] + 1):ho[k + 1]])
    end
    return cells
end

function _read_user_metadata(obj)
    kind = haskey(HDF5.attributes(obj), "kind") ? read(HDF5.attributes(obj)["kind"]) : nothing
    kind == "cellpolygons" && return _read_cellpolygons(obj)
    kind == "polygon" && return _matrix_polygon(read(obj))
    return read(obj)
end

function _parse_version_pair(v::AbstractString)
    parts = split(v, '.')
    maj = parse(Int, parts[1])
    min = length(parts) >= 2 ? parse(Int, parts[2]) : 0
    return (maj, min)
end

# Compare a file's format_version against SMLD_FORMAT_VERSION. Same major with file
# minor <= ours: fully supported. Newer minor: readable (extra fields ignored) but
# warn. Different major: refuse — the on-disk layout may be incompatible.
function _check_smld_format_version(file_version::AbstractString, filepath::String)
    fmaj, fmin = _parse_version_pair(file_version)
    cmaj, cmin = _parse_version_pair(SMLD_FORMAT_VERSION)
    if fmaj != cmaj
        error(
            "load_smld: \"$filepath\" has format_version $file_version, incompatible with " *
                "this reader's $SMLD_FORMAT_VERSION (major version differs)."
        )
    elseif fmin > cmin
        @warn "load_smld: \"$filepath\" format_version $file_version is newer than this " *
            "reader's $SMLD_FORMAT_VERSION; reading recognized fields and ignoring the rest."
    end
    return
end

"""
    load_smld(filepath::String) -> BasicSMLD

Load BasicSMLD from HDF5 file.

Returns a BasicSMLD with the saved emitters, camera, and metadata.
Automatically reconstructs the correct emitter type (including GaussMLE types
with PSF width fields).

Drift correction info is stored in metadata["drift_correction"] if present.

# Example
```julia
smld = load_smld("results.h5")
```
"""
function load_smld(filepath::String)
    return h5open(filepath, "r") do fid
        # Validate schema up front: a friendly error beats a raw KeyError deep in the read.
        haskey(fid, "metadata") || error("load_smld: \"$filepath\" is missing the /metadata group — not an SMLMAnalysis SMLD file?")
        haskey(fid, "emitters") || error("load_smld: \"$filepath\" is missing the /emitters group — not an SMLMAnalysis SMLD file?")

        # Read metadata
        meta = fid["metadata"]
        haskey(meta, "format_version") || error("load_smld: \"$filepath\" /metadata has no format_version")
        format_version = read(meta["format_version"])
        _check_smld_format_version(format_version, filepath)
        emitter_type_str = read(meta["emitter_type"])
        element_type_str = read(meta["element_type"])
        is_3d = read(meta["is_3d"])
        n_frames = read(meta["n_frames"])
        n_datasets = read(meta["n_datasets"])
        n_emitters = read(meta["n_emitters"])

        # Feature flags (may not exist in v1.0 files)
        has_psf_sigma = haskey(meta, "has_psf_sigma") ? read(meta["has_psf_sigma"]) : false
        has_psf_sigma_xy = haskey(meta, "has_psf_sigma_xy") ? read(meta["has_psf_sigma_xy"]) : false
        has_pvalue = haskey(meta, "has_pvalue") ? read(meta["has_pvalue"]) : false

        # Determine numeric type
        T = element_type_str == "Float32" ? Float32 : Float64

        # Read emitters
        em = fid["emitters"]

        if n_emitters > 0
            # Core fields
            x = read(em["x"])
            y = read(em["y"])
            photons = read(em["photons"])
            bg = read(em["bg"])
            σ_x = read(em["sigma_x"])
            σ_y = read(em["sigma_y"])
            σ_photons = read(em["sigma_photons"])
            σ_bg = read(em["sigma_bg"])
            frame = read(em["frame"])
            dataset = read(em["dataset"])
            track_id = read(em["track_id"])
            id = read(em["id"])

            # Optional 3D fields
            z = is_3d ? read(em["z"]) : nothing
            σ_z = is_3d ? read(em["sigma_z"]) : nothing

            # Optional PSF sigma fields (check both metadata flag and dataset existence)
            psf_sigma = (has_psf_sigma || haskey(em, "psf_sigma")) ? read(em["psf_sigma"]) : nothing
            σ_sigma = haskey(em, "sigma_psf_sigma") ? read(em["sigma_psf_sigma"]) : nothing

            # Optional PSF sigma_xy fields
            psf_sigma_x = (has_psf_sigma_xy || haskey(em, "psf_sigma_x")) ? read(em["psf_sigma_x"]) : nothing
            psf_sigma_y = (has_psf_sigma_xy || haskey(em, "psf_sigma_y")) ? read(em["psf_sigma_y"]) : nothing
            σ_sigma_x = haskey(em, "sigma_psf_sigma_x") ? read(em["sigma_psf_sigma_x"]) : nothing
            σ_sigma_y = haskey(em, "sigma_psf_sigma_y") ? read(em["sigma_psf_sigma_y"]) : nothing

            # Optional p-value
            pvalue = (has_pvalue || haskey(em, "pvalue")) ? read(em["pvalue"]) : nothing

            # Optional position covariance σ_xy (v1.2+; older files default it to 0)
            σ_xy = haskey(em, "sigma_xy") ? read(em["sigma_xy"]) : nothing
            # Optional off-diagonal 3D covariances σ_xz/σ_yz (3D fit types)
            σ_xz = haskey(em, "sigma_xz") ? read(em["sigma_xz"]) : nothing
            σ_yz = haskey(em, "sigma_yz") ? read(em["sigma_yz"]) : nothing

            # Background of the second view (fits of two views)
            bg2 = haskey(em, "bg2") ? read(em["bg2"]) : nothing
            σ_bg2 = haskey(em, "sigma_bg2") ? read(em["sigma_bg2"]) : nothing

            # Construct emitters based on type
            emitters = _construct_emitters(
                emitter_type_str, T, n_emitters, is_3d,
                x, y, z, photons, bg,
                σ_x, σ_y, σ_z, σ_photons, σ_bg, σ_xy, σ_xz, σ_yz,
                psf_sigma, σ_sigma,
                psf_sigma_x, psf_sigma_y, σ_sigma_x, σ_sigma_y,
                pvalue, bg2, σ_bg2,
                frame, dataset, track_id, id
            )
        else
            emitters = _empty_emitters(emitter_type_str, T, is_3d)
        end

        # Read camera
        cam_grp = fid["camera"]
        cam_type = read(cam_grp["type"])
        pixel_edges_x = read(cam_grp["pixel_edges_x"])
        pixel_edges_y = read(cam_grp["pixel_edges_y"])

        if cam_type == "IdealCamera"
            camera = IdealCamera(pixel_edges_x, pixel_edges_y)
        else
            # SCMOSCamera
            offset = read(cam_grp["offset"])
            gain = read(cam_grp["gain"])
            readnoise = read(cam_grp["readnoise"])
            qe = read(cam_grp["qe"])
            camera = SCMOSCamera(
                pixel_edges_x, pixel_edges_y;
                offset = offset, gain = gain,
                readnoise = readnoise, qe = qe
            )
        end

        # Build metadata dict
        metadata = Dict{String, Any}()

        # Read user metadata first, so the entries this file's own header gives below take
        # precedence over stale copies a re-saved result may carry.
        if haskey(fid, "user_metadata")
            user_meta = fid["user_metadata"]
            for key in keys(user_meta)
                metadata[key] = _read_user_metadata(user_meta[key])
            end
        end

        # Read provenance
        if haskey(fid, "provenance")
            prov = fid["provenance"]
            if haskey(prov, "source_file")
                metadata["source_file"] = read(prov["source_file"])
            end
        end

        # Store format info
        metadata["smld_format_version"] = format_version
        metadata["saved_package_version"] = haskey(meta, "package_version") ?
            read(meta["package_version"]) : "unknown"
        metadata["save_timestamp"] = haskey(meta, "save_timestamp") ?
            read(meta["save_timestamp"]) : "unknown"

        # Read drift correction if present
        if haskey(fid, "drift_correction")
            dc = fid["drift_correction"]
            drift_info = Dict{String, Any}()
            drift_info["model_type"] = read(dc["model_type"])
            if haskey(dc, "degree")
                drift_info["degree"] = read(dc["degree"])
            end
            if haskey(dc, "n_frames")
                drift_info["n_frames"] = read(dc["n_frames"])
            end
            if haskey(dc, "intra_n_frames")  # written since 0.3.0
                drift_info["intra_n_frames"] = read(dc["intra_n_frames"])
            end
            if haskey(dc, "intra_coefficients")
                drift_info["intra_coefficients"] = read(dc["intra_coefficients"])
            end
            if haskey(dc, "inter_shifts")
                drift_info["inter_shifts"] = read(dc["inter_shifts"])
            end
            metadata["drift_correction"] = drift_info
        end

        return BasicSMLD(emitters, camera, n_frames, n_datasets, metadata)
    end
end

"""
    _construct_emitters(...)

Internal: Construct emitters of the appropriate type based on emitter_type_str.
"""
function _construct_emitters(
        emitter_type_str::String, T::Type, n::Int, is_3d::Bool,
        x, y, z, photons, bg,
        σ_x, σ_y, σ_z, σ_photons, σ_bg, σ_xy, σ_xz, σ_yz,
        psf_sigma, σ_sigma,
        psf_sigma_x, psf_sigma_y, σ_sigma_x, σ_sigma_y,
        pvalue, bg2, σ_bg2,
        frame, dataset, track_id, id
    )
    if emitter_type_str == "Emitter2DFitSigmaXY" && psf_sigma_x !== nothing
        # GaussMLE anisotropic PSF type
        Emitter2DFitSigmaXY = GaussMLE.Emitter2DFitSigmaXY
        return [
            Emitter2DFitSigmaXY{T}(
                T(x[i]), T(y[i]),
                T(photons[i]), T(bg[i]),
                T(psf_sigma_x[i]), T(psf_sigma_y[i]),
                T(σ_x[i]), T(σ_y[i]),
                σ_xy !== nothing ? T(σ_xy[i]) : T(0),
                T(σ_photons[i]), T(σ_bg[i]),
                σ_sigma_x !== nothing ? T(σ_sigma_x[i]) : T(0),
                σ_sigma_y !== nothing ? T(σ_sigma_y[i]) : T(0),
                pvalue !== nothing ? T(pvalue[i]) : T(0),
                Int(frame[i]), Int(dataset[i]), Int(track_id[i]), Int(id[i])
            ) for i in 1:n
        ]

    elseif emitter_type_str == "Emitter2DFitSigma" && psf_sigma !== nothing
        # GaussMLE isotropic PSF type
        Emitter2DFitSigma = GaussMLE.Emitter2DFitSigma
        return [
            Emitter2DFitSigma{T}(
                T(x[i]), T(y[i]),
                T(photons[i]), T(bg[i]),
                T(psf_sigma[i]),
                T(σ_x[i]), T(σ_y[i]),
                σ_xy !== nothing ? T(σ_xy[i]) : T(0),
                T(σ_photons[i]), T(σ_bg[i]),
                σ_sigma !== nothing ? T(σ_sigma[i]) : T(0),
                pvalue !== nothing ? T(pvalue[i]) : T(0),
                Int(frame[i]), Int(dataset[i]), Int(track_id[i]), Int(id[i])
            ) for i in 1:n
        ]

    elseif emitter_type_str == "Emitter2DFitGaussMLE"
        # GaussMLE fixed-width 2D type (GaussianXYNB)
        Emitter2DFitGaussMLE = GaussMLE.Emitter2DFitGaussMLE
        return [
            Emitter2DFitGaussMLE{T}(
                T(x[i]), T(y[i]), T(photons[i]), T(bg[i]),
                T(σ_x[i]), T(σ_y[i]),
                σ_xy !== nothing ? T(σ_xy[i]) : T(0),
                T(σ_photons[i]), T(σ_bg[i]),
                pvalue !== nothing ? T(pvalue[i]) : T(0),
                Int(frame[i]), Int(dataset[i]), Int(track_id[i]), Int(id[i])
            ) for i in 1:n
        ]

    elseif emitter_type_str == "Emitter3DFitGaussMLE"
        # GaussMLE astigmatic 3D type (AstigmaticXYZNB)
        Emitter3DFitGaussMLE = GaussMLE.Emitter3DFitGaussMLE
        return [
            Emitter3DFitGaussMLE{T}(
                T(x[i]), T(y[i]), T(z[i]), T(photons[i]), T(bg[i]),
                T(σ_x[i]), T(σ_y[i]), T(σ_z[i]),
                σ_xy !== nothing ? T(σ_xy[i]) : T(0),
                σ_xz !== nothing ? T(σ_xz[i]) : T(0),
                σ_yz !== nothing ? T(σ_yz[i]) : T(0),
                T(σ_photons[i]), T(σ_bg[i]),
                pvalue !== nothing ? T(pvalue[i]) : T(0),
                Int(frame[i]), Int(dataset[i]), Int(track_id[i]), Int(id[i])
            ) for i in 1:n
        ]

    elseif emitter_type_str == "Emitter3DFitJoint" && bg2 !== nothing
        # GaussMLE 3D type of a fit to two views (JointSplinePSFModel)
        zeros_if_missing(v) = something(v, zeros(T, n))
        pvalue, σ_xy, σ_xz, σ_yz, σ_bg2 = map(zeros_if_missing, (pvalue, σ_xy, σ_xz, σ_yz, σ_bg2))
        return [
            GaussMLE.Emitter3DFitJoint{T}(;
                x = T(x[i]), y = T(y[i]), z = T(z[i]), photons = T(photons[i]), bg = T(bg[i]),
                σ_x = T(σ_x[i]), σ_y = T(σ_y[i]), σ_z = T(σ_z[i]), σ_xy = T(σ_xy[i]), σ_xz = T(σ_xz[i]), σ_yz = T(σ_yz[i]),
                σ_photons = T(σ_photons[i]), σ_bg = T(σ_bg[i]), pvalue = T(pvalue[i]), bg2 = T(bg2[i]), σ_bg2 = T(σ_bg2[i]),
                frame = Int(frame[i]), dataset = Int(dataset[i]), track_id = Int(track_id[i]), id = Int(id[i])
            ) for i in 1:n
        ]

    elseif is_3d
        # Standard 3D emitter (with full position covariance)
        return [
            Emitter3DFit{T}(
                T(x[i]), T(y[i]), T(z[i]),
                T(photons[i]), T(bg[i]),
                T(σ_x[i]), T(σ_y[i]), T(σ_z[i]),
                T(σ_photons[i]), T(σ_bg[i]);
                σ_xy = σ_xy !== nothing ? T(σ_xy[i]) : T(0),
                σ_xz = σ_xz !== nothing ? T(σ_xz[i]) : T(0),
                σ_yz = σ_yz !== nothing ? T(σ_yz[i]) : T(0),
                frame = Int(frame[i]),
                dataset = Int(dataset[i]),
                track_id = Int(track_id[i]),
                id = Int(id[i])
            ) for i in 1:n
        ]

    else
        # Standard 2D emitter (fallback)
        return [
            Emitter2DFit{T}(
                T(x[i]), T(y[i]),
                T(photons[i]), T(bg[i]),
                T(σ_x[i]), T(σ_y[i]),
                T(σ_photons[i]), T(σ_bg[i]);
                σ_xy = σ_xy !== nothing ? T(σ_xy[i]) : T(0),
                frame = Int(frame[i]),
                dataset = Int(dataset[i]),
                track_id = Int(track_id[i]),
                id = Int(id[i])
            ) for i in 1:n
        ]
    end
end

"""
    _empty_emitters(emitter_type_str, T, is_3d)

Internal: Create empty emitter vector of appropriate type.
"""
function _empty_emitters(emitter_type_str::String, T::Type, is_3d::Bool)
    if emitter_type_str == "Emitter2DFitSigmaXY"
        return GaussMLE.Emitter2DFitSigmaXY{T}[]
    elseif emitter_type_str == "Emitter2DFitSigma"
        return GaussMLE.Emitter2DFitSigma{T}[]
    elseif emitter_type_str == "Emitter2DFitGaussMLE"
        return GaussMLE.Emitter2DFitGaussMLE{T}[]
    elseif emitter_type_str == "Emitter3DFitGaussMLE"
        return GaussMLE.Emitter3DFitGaussMLE{T}[]
    elseif emitter_type_str == "Emitter3DFitJoint"
        return GaussMLE.Emitter3DFitJoint{T}[]
    elseif is_3d
        return Emitter3DFit{T}[]
    else
        return Emitter2DFit{T}[]
    end
end

"""
    smld_info(filepath::String)

Print summary info about an SMLD HDF5 file without loading all data.
"""
function smld_info(filepath::String)
    return h5open(filepath, "r") do fid
        meta = fid["metadata"]

        println("SMLD File: $filepath")
        println("  Format version: ", read(meta["format_version"]))
        println(
            "  Package: ", read(meta["package_name"]), " v",
            haskey(meta, "package_version") ? read(meta["package_version"]) : "?"
        )
        println("  Emitter type: ", read(meta["emitter_type"]))
        println("  Element type: ", read(meta["element_type"]))
        println("  Emitters: ", read(meta["n_emitters"]))
        println("  Frames: ", read(meta["n_frames"]))
        println("  Datasets: ", read(meta["n_datasets"]))

        # PSF fields info
        if haskey(meta, "has_psf_sigma") && read(meta["has_psf_sigma"])
            println("  PSF model: isotropic (σ)")
        elseif haskey(meta, "has_psf_sigma_xy") && read(meta["has_psf_sigma_xy"])
            println("  PSF model: anisotropic (σx, σy)")
        end

        if haskey(meta, "save_timestamp")
            println("  Saved: ", read(meta["save_timestamp"]))
        end

        if haskey(fid, "provenance") && haskey(fid["provenance"], "source_file")
            println("  Source: ", read(fid["provenance"]["source_file"]))
        end

        if haskey(fid, "drift_correction")
            dc = fid["drift_correction"]
            println("  Drift model: ", read(dc["model_type"]))
            if haskey(dc, "degree")
                println("    Degree: ", read(dc["degree"]))
            end
        end

        # Show available emitter fields
        if haskey(fid, "emitters")
            em = fid["emitters"]
            em_keys = sort(collect(keys(em)))
            println("  Emitter fields: ", join(em_keys, ", "))
        end
    end
end
