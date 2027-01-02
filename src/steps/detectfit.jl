"""
Combined Detect+Fit step as a pure function.

Supports three calling modes:
1. **Vector of image stacks**: `detectfit(data::Vector{<:AbstractArray{<:Real,3}}, camera, cfg)`
   Each element is a dataset. Primary path.
2. **Single image stack**: `detectfit(images::AbstractArray{<:Real,3}, camera, cfg)`
   Wraps into a 1-element vector.
3. **File-based**: `detectfit(camera, cfg)` with `cfg.path`/`cfg.paths` set.
   Loads each dataset from file, processes, frees memory.

For each dataset:
1. Detect ROIs via SMLMBoxer.getboxes
2. Fit localizations via GaussMLE.fit
3. Append to combined SMLD
"""

"""
    DetectFitConfig <: AbstractSMLMConfig

Combined detection and fitting step. Detects ROIs via SMLMBoxer and fits
localizations via GaussMLE in a single step, with per-dataset processing.

# Embedded Configs
- `boxer::BoxerConfig`: Detection parameters (boxsize, min_photons, psf_sigma, etc.)
- `fitter::GaussMLEConfig`: Fitting parameters (psf_model, iterations, constraints, etc.)

# Learned PSF, and two views
- `psf_file`: a PSF to fit with in x, y and z, saved by PSFLearning or `MicroscopePSFs.save_psf`: a 3D `SplinePSF`,
  or the `MultiChannelPSF` of two views. It takes the place of `fitter.psf_model`, which then stays at its default
- `psf_z_range`: the range of z to fit in, microns, such as `(-0.6, 0.6)`; `nothing` takes all that the PSF covers
- `views`: a [`TwoViewConfig`](@ref), for a movie with two images of each molecule (polarizations, or focal planes)

# Data Source Keywords (for file-based workflows)
- `path`: Single H5 file path
- `paths`: Vector of H5 file paths (one per dataset)
- `dataset_frames`: Explicit frame ranges per dataset; requires `path`
- `h5_format`: `:auto`, `:smart`, or `:mic`

Choose either `path` or `paths`. Conflicting source keywords raise `ArgumentError`
at construction.

Datasets with no detected ROIs are skipped with a warning, retaining their dataset
indices and zero-fit info entries. If no dataset yields localizations, an error
suggests detection and camera settings to check.

Files load as `[y, x]` then frame (lab image layout, decision 0040; SMLMDocs `pixels.md`,
<https://JuliaSMLM.github.io/SMLMDocs.jl/dev/pixels/>). A dataset's `dimension_order`
attribute decides the stored layout; legacy untagged SMART and MATLAB MIC files (stored
`[x, y]`) are converted once at load, see [`load_smart_h5`](@ref) and
[`load_mic_h5`](@ref). The camera's per-pixel maps must be `(ny, nx)`.

# Camera
- `camera`: the camera of the images
- `pixel_size`, `qe`: build it from the calibration in a MIC file instead
- `gain`: `:map` takes the gain of each pixel from the camera's gain map; `:uniform` takes one gain
  for all pixels, 1 over the mean of the map's counts per electron, and keeps the maps of offset and
  read noise. Pixels more than a factor of 2 from the median count as dead. For a camera whose gain
  map is wrong, of which detection warns

# Dataset Selection
- `datasets`: Optional `AbstractVector{Int}` (e.g. `1:19` or `[1,2,3,5]`) selecting a
  subset of the resolved source slots. Applies uniformly across all source modes:
  MIC auto-blocks, multi-path `paths`, explicit `dataset_frames`, and in-memory
  `Vector{Array}` input. Selected slots are reindexed to contiguous `1:length(datasets)`
  in the output SMLD (original source indices preserved in `DetectFitInfo.selected_source_indices`).
  Default `nothing` uses all resolved slots.
"""
@kwdef struct DetectFitConfig <: SMLMCore.AbstractSMLMConfig
    # Embedded upstream configs
    boxer::SMLMBoxer.BoxerConfig = SMLMBoxer.BoxerConfig(boxsize = 9, psf_sigma = 0.135)
    fitter::GaussMLEConfig = GaussMLEConfig(psf_model = GaussianXYNBS())

    # Camera (optional - injected by AnalysisConfig pipeline, required for standalone analyze())
    camera::Union{SMLMCore.AbstractCamera, Nothing} = nothing

    # Data source (for file-based workflows)
    path::Union{String, Nothing} = nothing
    paths::Union{Vector{String}, Nothing} = nothing
    dataset_frames::Union{Vector{UnitRange{Int}}, Nothing} = nothing

    # Dataset selection: subset of resolved source slots to include
    datasets::Union{Vector{Int}, Nothing} = nothing

    # H5 format: :auto (detect), :smart (SMART microscope), :mic (MATLAB Instrument Control)
    h5_format::Symbol = :auto

    # Auto-camera from MIC H5: when set with camera=nothing and h5_format=:mic,
    # an SCMOSCamera is built at detectfit time from the calibration in each file
    pixel_size::Union{Float64, Nothing} = nothing
    qe::Float64 = 1.0

    # :map takes the gain of each pixel from the camera's map, :uniform one gain for all pixels
    gain::Symbol = :map

    # DEBUG-verbosity detection frame movies: realtime playback fps (= 1/exposure_s) for the
    # per-gallery-frame MP4s written under <step>/frame_movies/. nothing -> 20 fps fallback.
    movie_fps::Union{Float64, Nothing} = nothing

    # A learned PSF in place of fitter.psf_model, and the range of z to fit in
    psf_file::Union{String, Nothing} = nothing
    psf_z_range::Union{Tuple{Float64, Float64}, Nothing} = nothing

    # Two images of each molecule
    views::Union{TwoViewConfig, Nothing} = nothing

    # `datasets` accepts any AbstractVector{Int} at the call site (e.g. a UnitRange
    # like `1:19`) but is stored as a concrete Vector{Int} so the field type isn't
    # the abstract AbstractVector{Int}.
    function DetectFitConfig(
            boxer, fitter, camera, path, paths, dataset_frames,
            datasets, h5_format, pixel_size, qe, gain, movie_fps, psf_file, psf_z_range, views
        )
        path !== nothing && paths !== nothing && throw(
            ArgumentError(
                "DetectFitConfig: path and paths cannot both be set; use path for one file or paths for multiple files."
            )
        )
        dataset_frames !== nothing && path === nothing && throw(
            ArgumentError(
                "DetectFitConfig.dataset_frames requires path; use path with frame ranges to split one file, or omit dataset_frames with paths."
            )
        )
        camera !== nothing && (pixel_size !== nothing || qe != 1.0) && throw(
            ArgumentError(
                "DetectFitConfig: the camera carries its own pixel size and QE; " *
                    "build it with build_camera_from_mic_h5(path; pixel_size, qe) instead."
            )
        )
        gain in (:map, :uniform) || throw(
            ArgumentError("DetectFitConfig.gain must be :map (the gain of each pixel) or :uniform (one gain for all pixels), not :$gain")
        )
        psf_z_range === nothing || (psf_file !== nothing && all(isfinite, psf_z_range) && psf_z_range[1] < psf_z_range[2]) || throw(
            ArgumentError("DetectFitConfig.psf_z_range is the lowest and the highest z to fit, in microns, with the PSF of psf_file; got $psf_z_range" * (psf_file === nothing ? " without a psf_file" : ""))
        )
        if views !== nothing && views.paths2 !== nothing
            n = path !== nothing ? 1 : paths !== nothing ? length(paths) : 0
            length(views.paths2) == n || throw(
                ArgumentError("TwoViewConfig.paths2 gives $(length(views.paths2)) files for view 2, and DetectFitConfig's path or paths $n for view 1; they belong together one by one")
            )
        end
        new(
            boxer, fitter, camera, path, paths, dataset_frames,
            datasets === nothing ? nothing : collect(Int, datasets),
            h5_format, pixel_size, qe, gain, movie_fps, psf_file, psf_z_range, views
        )
    end
end

# The images of two views that two cameras took: one stack for each dataset in both, or a single dataset.
const _ImagePair = Tuple{Vector{<:AbstractArray{<:Real, 3}}, Vector{<:AbstractArray{<:Real, 3}}}
const _StackPair = Tuple{AbstractArray{<:Real, 3}, AbstractArray{<:Real, 3}}

# Remove this empty-batch guard once GaussMLE returns an empty result for an empty batch.
_empty_gaussmle_fit_info() = GaussMLE.GaussMLEFitInfo(0.0, :cpu, -1, 0, 0, 0, 0, 0)  # -1: GaussMLE's CPU device id

# BasicSMLD stores a single scalar `n_frames` (= max over datasets), but downstream
# absolute-frame indexing `(dataset-1)*n_frames + frame` and LegendrePoly drift
# normalization to [-1, 1] both assume every dataset has that same length. Unequal
# per-dataset frame counts (reachable with MIC multi-block acquisitions) therefore
# silently misplace frames. We can't fix the scalar without an upstream type change,
# so warn loudly when the assumption is violated.
function _warn_unequal_frame_counts(frames_per_dataset::Vector{Int}, verbose::Int)
    length(frames_per_dataset) > 1 || return
    all(==(frames_per_dataset[1]), frames_per_dataset) && return
    verbose >= Verbosity.PROGRESS && @warn string(
        "detectfit: datasets have unequal frame counts $(frames_per_dataset); ",
        "BasicSMLD stores a single n_frames=$(maximum(frames_per_dataset)). Downstream ",
        "per-dataset frame math (drift normalization, localizations-per-frame plot) ",
        "assumes equal-length datasets and may misplace frames."
    )
    return
end

"""
Fields whose value must be finite for an emitter to survive `_drop_nonfinite_emitters`
(checked only if the concrete emitter type has that field). These are the
localization's actual fit result and its own uncertainty. NOT checked, deliberately:
`pvalue`, `σ_photons`, `σ_bg`, `σ_σ`, `σ_σx`, `σ_σy` — these are diagnostics, not the
fit itself, and a NaN `pvalue` is already rejected by the optional FilterConfig
`pvalue` range where that matters.
"""
const _NONFINITE_CHECK_FIELDS = (
    :x, :y, :z, :photons, :bg, :bg2, :σ_x, :σ_y, :σ_z, :σ_xy, :σ_xz, :σ_yz, :σ, :σx, :σy,
)

"""
    _drop_nonfinite_emitters(emitters) -> (kept, n_dropped)

Drop every emitter with a non-finite value (NaN/Inf) in any of `_NONFINITE_CHECK_FIELDS`
that its concrete type has. GaussMLE gives an infinite uncertainty to a fit whose position, width or
photon number ends at its limit, and non-finite values on an ill-conditioned ROI; keeping them poisons every downstream step that assumes finite
floats (rendering, filtering, drift correction). Checking a fixed tuple of field names
via `hasfield`/`getfield` (rather than looping over `fieldnames(typeof(e))` and testing
`isa AbstractFloat`) lets this constant-fold per concrete emitter type.
"""
function _drop_nonfinite_emitters(emitters::AbstractVector)
    isfinite_emitter(e) = all(_NONFINITE_CHECK_FIELDS) do f
        !hasfield(typeof(e), f) || isfinite(getfield(e, f))
    end
    kept = filter(isfinite_emitter, emitters)
    return kept, length(emitters) - length(kept)
end

# GaussMLE includes the camera edge origin in its physical emitter coordinates.
# crop_camera preserves that origin, so these bounds also apply to ROI crops.
function _drop_out_of_field_emitters!(emitters::AbstractVector, camera::SMLMCore.AbstractCamera)
    xmin, xmax = first(camera.pixel_edges_x), last(camera.pixel_edges_x)
    ymin, ymax = first(camera.pixel_edges_y), last(camera.pixel_edges_y)
    n_before = length(emitters)
    filter!(emitters) do e
        # Leave non-finite positions to the existing non-finite check/count.
        !isfinite(e.x) || !isfinite(e.y) || (xmin <= e.x <= xmax && ymin <= e.y <= ymax)
    end
    return n_before - length(emitters)
end

"""
    detectfit(data, camera, cfg; kwargs...) -> (smld, DetectFitInfo)

Run combined detection and fitting on image data.

# Arguments
- `data::Vector{<:AbstractArray{<:Real,3}}`: Vector of image stacks (one per dataset)
- `camera::AbstractCamera`: Camera model
- `cfg::DetectFitConfig`: Detection and fitting configuration

With a camera for each of two views, `data` is a pair, the stacks of view 1 and those of view 2 (see [`TwoViewConfig`](@ref)).

# Keywords
- `outdir::Union{String,Nothing}=nothing`: Output directory for results
- `step_number::Int=1`: Step number in the pipeline
- `verbose::Int=Verbosity.STANDARD`: Verbosity level

# Returns
`(smld::BasicSMLD, info::DetectFitInfo)`
"""
function detectfit(
        data::Union{Vector{<:AbstractArray{<:Real, 3}}, _ImagePair}, camera::SMLMCore.AbstractCamera, cfg::DetectFitConfig;
        outdir::Union{String, Nothing} = nothing,
        step_number::Int = 1,
        verbose::Int = Verbosity.STANDARD,
        checkpoint::Int = Checkpoint.EXPENSIVE
    )
    cfg = _resolve_psf(cfg, camera)
    v = verbose
    dir = step_outdir(outdir, step_number, cfg)

    # With pixel_size set, the path is there to build the camera.
    (cfg.path === nothing && cfg.paths === nothing) || cfg.pixel_size !== nothing ||
        @warn "detectfit: fitting the images passed; none are read from DetectFitConfig's path/paths/dataset_frames"

    # Apply dataset selection (Option C: uniform across all source modes)
    selected_indices = cfg.datasets === nothing ? nothing : collect(cfg.datasets)
    (data, camera2_of) = _with_second_view(data, cfg)
    data = _select_sources(data, cfg.datasets)
    n_datasets_val = length(data)

    v >= Verbosity.PROGRESS && @info "[$step_number] $(step_name(cfg))" n_datasets = n_datasets_val psf_model = _model_name(cfg.fitter.psf_model)

    # `data` is already materialized; the core iterates it directly.
    return _detectfit_core(
        data, camera, cfg; outdir = outdir, dir = dir, v = v, checkpoint = checkpoint,
        n_datasets_val = n_datasets_val, selected_indices = selected_indices, camera2_of
    )
end

# The stacks of both views dataset by dataset, and the camera of view 2; the images as they are when one camera took them all.
function _with_second_view(data, cfg::DetectFitConfig)
    own_camera = cfg.views !== nothing && cfg.views.camera2 !== nothing
    if !(data isa _ImagePair)
        own_camera && throw(ArgumentError("TwoViewConfig has a camera for view 2, so the images must be a pair: (images of view 1, images of view 2)"))
        return data, nothing
    end
    own_camera || throw(
        ArgumentError("the images are a pair, those of two views, but DetectFitConfig has no camera for the second: set views = TwoViewConfig(camera2 = ...) and a psf_file")
    )
    (first_view, second_view) = data
    length(first_view) == length(second_view) || throw(ArgumentError("view 1 has $(length(first_view)) datasets and view 2 has $(length(second_view))"))
    return collect(zip(first_view, second_view)), Returns(cfg.views.camera2)
end

# How to get the counts of a TIFF from what TiffImages returns: gray pixels and the number type of the file.
_tiff_counts(T) = "Array(reinterpret($T, stack))"
const _GRAY_COUNTS = let Colors = CairoMakie.Makie.Colors, Fixed = Colors.FixedPointNumbers
    Dict{Type, Type}(
        Colors.Gray{Fixed.N0f8} => UInt8, Colors.Gray{Fixed.N0f16} => UInt16, Colors.Gray{Fixed.N0f32} => UInt32,
        Colors.Gray{Fixed.Q0f15} => Int16, Colors.Gray{Float32} => Float32
    )
end

# Whether the camera takes pixel values as photons: an IdealCamera, or a camera without offset and gain.
_takes_photons(camera) = camera isa IdealCamera || (all(iszero, camera.offset) && all(isone, camera.gain))

const _COUNTS_ADVICE = "For the counts a camera writes, give an SCMOSCamera with its read noise, offset, gain and quantum efficiency; " *
    "photons, background and p-values are wrong without them."

# What to say when a camera's counts come with a camera that takes them for photons; empty when they
# do not. Counts are recognized by their type or by coming from a microscope's file.
function _counts_problem(camera, images, from_file)
    (from_file || eltype(images) <: Unsigned) && _takes_photons(camera) || return ""
    source = from_file ? "the images come from a camera file" : "the images are unsigned integers, as cameras write them"
    kind = camera isa IdealCamera ? "an IdealCamera" : "a camera with offset 0 and gain 1"
    return "$source, but $kind takes pixel values as photons. $_COUNTS_ADVICE" * (from_file ? "" : " Images that hold photons can be given as Float32.")
end

# Fits of single molecules have p-values spread evenly from 0 to 1. Neighbors, a PSF unlike the
# model and most errors of a calibration lower them. Only images less noisy than the camera model
# says raise them: with the camera's offset taken for light, or averaged or smoothed. A median above
# this value, over at least _MIN_NOISE_FITS fits, is worth a warning. Right fits have
# such p-values too when the background is under the lowest one the fitter takes, 0.01 photons per
# pixel; the limit of 1 keeps well away from that. Choices.
const _LOW_NOISE_PVALUE = 0.95
const _MIN_NOISE_FITS = 50
const _MIN_NOISE_BACKGROUND = 1.0

# What to say when images are less noisy than the camera model allows; empty when they are not.
function _noise_problem(emitters, camera)
    length(emitters) >= _MIN_NOISE_FITS && _has_pvalue(emitters) || return ""
    median(e.pvalue for e in emitters) > _LOW_NOISE_PVALUE && median(e.bg for e in emitters) >= _MIN_NOISE_BACKGROUND || return ""
    advice = _takes_photons(camera) ? "Raw counts with their offset are. $_COUNTS_ADVICE" :
        "Check the camera's offset, gain and read noise, and that the images are neither averaged nor smoothed."
    return "the images are less noisy than the camera model says (median p-value of the fits above $_LOW_NOISE_PVALUE). $advice"
end

# The detection threshold in units of the noise. Detection subtracts the image blurred by twice the PSF width from the
# image blurred by the PSF width. With the width s in pixels, a spot of N photons then stands 0.252 N / (s * noise)
# standard deviations above an even background, where `noise` is that of one pixel in photons (within 5 % for
# s of 1 or more). Below about 4, false detections add up quickly; at 5 they are rare.
const _SPOT_OVER_NOISE = 0.252
const _GOOD_THRESHOLD = 5.0
const _LOW_THRESHOLD = 4.0
const _HIGH_THRESHOLD = 10.0
# Photoelectrons. Below about 3 per pixel of background the noise has a longer tail than a Gaussian, and 5 times it lets more noise in.
const _LEAST_THRESHOLD = 40.0

# Of the pixels that are not dead.
_read_variance(camera) = camera isa SMLMCore.SCMOSCamera ? _usual_value(camera.readnoise)^2 : 0.0
_median_qe(camera) = camera isa SMLMCore.SCMOSCamera ? _usual_value(camera.qe; above = 0) : 1.0

# How many times the noise `min_photons` is at the median background of the fits, and what 5 times is; `nothing` when the
# threshold is not set in photons or nothing was fitted. The fitted background is in photoelectrons.
function _threshold_over_noise(boxer, camera, emitters)
    (boxer.psf_sigma === nothing || isempty(emitters)) && return nothing
    background = max(median(e.bg for e in emitters), 0)
    variance = background + _read_variance(camera)
    qe = _median_qe(camera)
    variance > 0 && qe > 0 || return nothing
    width = boxer.psf_sigma / (camera.pixel_edges_x[2] - camera.pixel_edges_x[1])
    one = width * sqrt(variance) / qe / _SPOT_OVER_NOISE       # photons that stand one standard deviation above
    return (; times = boxer.min_photons / one, good = max(_GOOD_THRESHOLD * one, _LEAST_THRESHOLD / qe), background)
end

function _threshold_text(t)
    text = "$(round(t.times, sigdigits = 2)) times the noise at the median background of $(round(t.background, digits = 1)) photoelectrons per pixel; a good value is min_photons = $(round(Int, t.good))"
    t.times > _HIGH_THRESHOLD && return "$text. Dimmer molecules are lost"
    t.times < _LOW_THRESHOLD && return "$text. Many detections can be noise"
    return text
end

# What was checked of a camera so far, over the datasets.
@kwdef mutable struct _CameraChecks
    counts_problem::String = ""          # a camera's counts given as photons; said once, before the fits
    gain_check::Union{GainMapCheck, Nothing} = nothing       # the last check of a gain map
    checked_gain::Any = nothing          # the map that needs none any more
end

# Check a dataset's camera against its images, and mark the pixels it says are stuck. `where` opens the message on the gain map.
function _check_camera!(checks::_CameraChecks, images, camera, from_file, where)
    if isempty(checks.counts_problem)
        checks.counts_problem = _counts_problem(camera, images, from_file)
        isempty(checks.counts_problem) || @warn "detectfit: $(checks.counts_problem)"
    end
    camera = _mark_stuck_pixels(camera)
    # Each gain map until it is settled, and none after the first that does harm: one warning is enough.
    if (checks.gain_check === nothing || !_does_harm(checks.gain_check)) && !isequal(_gain_of(camera), checks.checked_gain)
        found = _check_gain_map(images, camera)
        if found !== nothing
            checks.gain_check = found
            _is_settled(found) && (checks.checked_gain = _gain_of(camera))
            _does_harm(found) && @warn "detectfit: $where$(_gain_map_problem(found))"
        end
    end
    return camera
end

# Shared core for both the in-memory and file-based detectfit paths. `image_stacks`
# is any iterable yielding one image stack per dataset — a materialized Vector (in
# memory) or a lazy generator that loads one file at a time (file-based). The two
# public methods differ only in how they build `image_stacks`; everything from the
# per-dataset detect/fit loop through overlay assembly, the SMLD build, and output
# writing lives here. `camera` is that of the first dataset, which the result carries;
# `camera_of(ds)` is that of dataset `ds`, `nothing` when one camera counts for all.
# With a second camera for the second view, each element is a pair of stacks and `camera2_of(ds)` is that camera.
function _detectfit_core(
        image_stacks, camera::SMLMCore.AbstractCamera, cfg::DetectFitConfig;
        outdir::Union{String, Nothing}, dir::Union{String, Nothing},
        v::Int, checkpoint::Int, n_datasets_val::Int,
        selected_indices::Union{Vector{Int}, Nothing}, from_file::Bool = false, camera_of = nothing, camera2_of = nothing
    )
    chosen_gain(camera) = cfg.gain === :uniform ? _uniform_gain(camera) : camera
    camera = chosen_gain(camera)

    # Process each dataset. Each dataset's fit yields an already-concretely-typed
    # emitter vector (BasicSMLD{T,E} is parametric); collect those per-dataset
    # vectors and vcat once at the end instead of pushing into an AbstractEmitter[]
    # and narrowing it back to a concrete type afterwards.
    emitter_batches = []
    n_frames_per_dataset = 0
    frames_per_dataset = Int[]   # actual per-dataset frame counts (equal-length check)
    total_rois = 0
    total_fits = 0
    total_out_of_field = 0
    checks, checks2 = _CameraChecks(), _CameraChecks()       # of the camera, and of a second one
    view_counts, view_differences, view_offsets = (n_both = 0, n_view1 = 0, n_view2 = 0, n_outside = 0), _ViewDifference[], _ViewOffsets()
    brightest = -Inf             # largest pixel of the datasets in which nothing was detected
    calibrations = @NamedTuple{gain::Float64, offset::Float64, readnoise::Float64}[]      # of each dataset, when they have their own

    # Collect info from each dataset (tuple-pattern)
    all_boxes_info = []
    all_fit_info = []

    # Sample data for overlay plots (capture 12 frames spread across all datasets for 3x4 grid)
    n_sample_frames = 12
    sample_image_slices = []
    sample_roi_data = []
    sample_roi_x = Int[]
    sample_roi_y = Int[]
    sample_roi_frames = Int[]       # remapped to 1:n_total_samples for indexing sample_images
    sample_ds_frames = Tuple{Int, Int}[]  # (dataset, frame in dataset) of each sampled frame
    sample_slices2, sample_roi2_x, sample_roi2_y = [], Int[], Int[]       # the same frames and boxes in view 2
    samples_collected = 0
    # With more datasets than samples, take one frame from each of n_sample_frames datasets
    # spread from the first to the last, not from the first n_sample_frames datasets.
    sampled_datasets = n_datasets_val > n_sample_frames ?
        [round(Int, x) for x in range(1, n_datasets_val, length = n_sample_frames)] : collect(1:n_datasets_val)
    sample_movie_stacks = Vector{Any}()   # DEBUG: ~100-frame raw window per gallery frame
    sample_movie_starts = Int[]           # frame in dataset of each window's first frame

    t = @elapsed begin
        for (ds, stack) in enumerate(image_stacks)
            images, images2 = stack isa Tuple ? stack : (stack, nothing)
            n_frames_ds = size(images, 3)
            n_frames_per_dataset = max(n_frames_per_dataset, n_frames_ds)
            push!(frames_per_dataset, n_frames_ds)
            camera_ds = camera_of === nothing ? camera : chosen_gain(camera_of(ds))
            camera_of === nothing || push!(calibrations, map(_usual_value, (; camera_ds.gain, camera_ds.offset, camera_ds.readnoise)))
            dataset_text = n_datasets_val == 1 ? "" : "dataset $ds: "
            camera_ds = _check_camera!(checks, images, camera_ds, from_file, dataset_text)
            camera2_ds = images2 === nothing ? nothing : _check_camera!(checks2, images2, chosen_gain(camera2_of(ds)), from_file, dataset_text * "camera of view 2: ")

            v >= Verbosity.PROGRESS && @info "  Dataset $ds: $(size(images)) images"

            # Detect (tuple-pattern: returns (ROIBatch, BoxesInfo)). `rois` is what the fit gets: the boxes, or those of both views.
            if cfg.views === nothing
                (rois, boxes_info) = SMLMBoxer.getboxes(images, camera_ds, cfg.boxer)
                roi_batch = rois
            else
                images, camera_ds, images2, camera2_ds = _split_views(cfg.views, images, camera_ds, images2, camera2_ds)
                distance = _pair_distance(cfg.views, cfg.boxer, camera_ds)
                (rois, boxes_info, seen, found, offsets) = _boxes_in_two_views(images, camera_ds, images2, camera2_ds, cfg.fitter.psf_model.registration, cfg.boxer, distance)
                roi_batch = first(rois)
                view_counts = map(+, view_counts, found)
                append!(view_offsets, offsets)
                append!(view_differences, _view_differences(rois, seen, cfg.fitter, ds))
            end
            push!(all_boxes_info, boxes_info)
            n_rois = length(roi_batch)
            total_rois += n_rois

            # Fit (tuple-pattern: returns (BasicSMLD, FitInfo))
            if n_rois == 0
                v >= Verbosity.PROGRESS && @warn "detectfit: Dataset $ds has no detected ROIs; skipping fitting"
                smld_ds = nothing
                fit_info = _empty_gaussmle_fit_info()
                brightest = max(brightest, maximum(images; init = -Inf))
                n_fits = 0
                n_out_of_field = 0
            else
                (smld_ds, fit_info) = GaussMLE.fit(rois, cfg.fitter)
                n_fits = length(smld_ds.emitters)
                n_out_of_field = _drop_out_of_field_emitters!(smld_ds.emitters, smld_ds.camera)
            end
            push!(all_fit_info, fit_info)
            total_fits += n_fits
            total_out_of_field += n_out_of_field

            removed = n_out_of_field == 0 ? "" : ", $n_out_of_field out-of-field fits removed"
            v >= Verbosity.PROGRESS && @info "    $n_rois ROIs -> $n_fits fits (detect: $(round(boxes_info.elapsed_s, digits = 2))s/$(boxes_info.backend), fit: $(round(fit_info.elapsed_s, digits = 2))s/$(fit_info.backend)$removed)"

            # Capture sample data spread across all datasets for overlay plots
            if dir !== nothing && samples_collected < n_sample_frames && ds in sampled_datasets
                remaining = n_sample_frames - samples_collected
                remaining_ds = count(>=(ds), sampled_datasets)
                n_this = clamp(remaining ÷ remaining_ds, 1, min(n_frames_ds, remaining))
                idxs = n_this == 1 ? [cld(n_frames_ds, 2)] : [round(Int, x) for x in range(1, n_frames_ds, length = n_this)]

                for idx in idxs
                    push!(sample_image_slices, collect(images[:, :, idx]))
                    push!(sample_ds_frames, (ds, idx))
                    rois isa Tuple && push!(sample_slices2, collect(images2[:, :, idx]))
                    if v >= Verbosity.DEBUG
                        # 100-frame window kept in-block (shifted if idx near the block end);
                        # the gallery frame idx is always within it. Order matches sample_ds_frames.
                        i1 = clamp(idx, 1, max(1, n_frames_ds - 99))
                        push!(sample_movie_stacks, collect(images[:, :, i1:min(i1 + 99, n_frames_ds)]))
                        push!(sample_movie_starts, i1)
                    end
                end

                frame_to_sample = Dict(f => samples_collected + i for (i, f) in enumerate(idxs))
                for (ri, f) in enumerate(roi_batch.frame_indices)
                    if haskey(frame_to_sample, f)
                        push!(sample_roi_data, roi_batch.data[:, :, ri])
                        push!(sample_roi_x, roi_batch.x_corners[ri])
                        push!(sample_roi_y, roi_batch.y_corners[ri])
                        push!(sample_roi_frames, frame_to_sample[f])
                        if rois isa Tuple
                            push!(sample_roi2_x, last(rois).x_corners[ri])
                            push!(sample_roi2_y, last(rois).y_corners[ri])
                        end
                    end
                end
                samples_collected += n_this
            end

            # Set dataset field in place (all emitter types are mutable) and
            # accumulate this dataset's already-concretely-typed vector.
            if smld_ds !== nothing
                for e in smld_ds.emitters
                    e.dataset = ds
                end
                push!(emitter_batches, smld_ds.emitters)
            end
        end

        # Absolute frame of a dataset's frame, by the rule every later step uses (the filter
        # step matches fits to these frames with it), known once every dataset is loaded.
        abs_frame(d, f) = (d - 1) * n_frames_per_dataset + f
        sample_abs_frames = [abs_frame(d, f) for (d, f) in sample_ds_frames]
        sample_movie_starts = [abs_frame(d, f) for ((d, _), f) in zip(sample_ds_frames, sample_movie_starts)]

        # Assemble sample data for overlay plots
        sample_images = nothing
        sample_roi_batch = nothing
        sample_original_frames = nothing
        if !isempty(sample_image_slices)
            sample_images = stack(sample_image_slices)
            sample_original_frames = sample_abs_frames
            if !isempty(sample_roi_data)
                sample_roi_batch = ROIBatch(
                    stack(sample_roi_data),      # cat(boxes...) overflows the stack from some thousands of boxes on
                    sample_roi_x, sample_roi_y, sample_roi_frames, camera
                )
            end
        end
    end

    two_views = nothing
    if cfg.views !== nothing
        camera = _view_camera(camera, cfg.views.region1, cfg.views.origin)      # positions are in view 1
        two_views = _two_view_info(view_differences, view_offsets, view_counts, cfg.fitter.psf_model, _pair_distance(cfg.views, cfg.boxer, camera), n_datasets_val)
        isempty(two_views.problem) || @warn "detectfit: $(two_views.problem)"
    end

    # Concatenate the per-dataset (already concretely-typed) emitter vectors. A
    # single fitter yields one concrete emitter type across every dataset, so this
    # vcat produces a concrete Vector{E} directly -- no AbstractEmitter[] narrowing
    # step needed. Keeping BasicSMLD{T,AbstractEmitter} would erase that concrete
    # type, breaking type-stable dispatch and making save_smld mislabel the file so
    # a reload degrades to base Emitter2DFit (dropping the PSF-width σ).
    all_emitters = isempty(emitter_batches) ? AbstractEmitter[] : reduce(vcat, emitter_batches)

    # No fits at all signals a misconfiguration. Fits removed during cleanup can
    # legitimately leave an empty SMLD; return their removal counts in that case.
    if total_fits == 0
        error(
            "detectfit: no localizations found across all $n_datasets_val dataset(s) " *
                "($total_rois ROIs detected, 0 fits). Common causes: detection threshold too " *
                "high, boxsize too small, or a camera gain/offset mismatch. Check " *
                "BoxerConfig (psf_sigma, min_photons) and the camera calibration." *
                (two_views === nothing || two_views.n_outside == 0 ? "" : " $(two_views.n_outside) molecules were left out because the registration puts them outside the other view.") *
                (
                0 < brightest <= 1 ? " No pixel is above $(round(brightest, sigdigits = 3)): a TIFF opened with TiffImages holds " *
                    "gray values from 0 to 1, and $(_tiff_counts(UInt16)) gives the counts of a 16-bit file." : ""
            )
        )
    end

    _warn_unequal_frame_counts(frames_per_dataset, v)

    emitters, n_nonfinite = _drop_nonfinite_emitters(all_emitters)
    # A few are usual: stats.md counts them. 1 % is a choice.
    n_nonfinite > max(10, total_fits / 100) && @warn "detectfit: dropped $n_nonfinite of $total_fits fits without a finite result. " *
        "A fit whose position, width or photon number ends at its limit has an infinite uncertainty. So many of them " *
        "point to fits of noise, single bright pixels of the camera, or a wrong BoxerConfig boxsize or psf_sigma."
    if isempty(emitters)
        @warn "detectfit: every fit was removed during cleanup ($n_nonfinite non-finite, " *
            "$total_out_of_field outside the camera); returning an empty result."
    end

    problem = isempty(checks.counts_problem) ? _noise_problem(emitters, camera) : ""
    isempty(problem) || @warn "detectfit: $problem"

    set_width = cfg.boxer.psf_sigma
    metadata = Dict{String, Any}("frames_per_dataset" => frames_per_dataset)
    set_width === nothing || (metadata[_SET_WIDTH_KEY] = set_width)
    if !isempty(calibrations)        # the result's camera is only the first dataset's
        foreach(f -> metadata["camera_$(f)_by_dataset"] = getproperty.(calibrations, f), fieldnames(eltype(calibrations)))
    end
    smld = BasicSMLD(emitters, camera, n_frames_per_dataset, n_datasets_val, metadata)

    detect_info = DetectFitInfo(
        boxes_info = all_boxes_info, fit_info = all_fit_info,
        n_datasets = n_datasets_val, n_rois = total_rois, n_fits = total_fits,
        n_frames_per_dataset = n_frames_per_dataset, elapsed_s = t,
        selected_source_indices = selected_indices, n_nonfinite = n_nonfinite,
        n_out_of_field = total_out_of_field, width_stats = _width_stats(smld, frames_per_dataset, set_width),
        gain_check = checks.gain_check, two_views = two_views
    )

    if dir !== nothing
        _save_detectfit_outputs!(
            dir, outdir, smld, camera, cfg, v, t, total_rois, total_fits,
            n_datasets_val, n_frames_per_dataset,
            sample_images, sample_roi_batch, sample_original_frames,
            detect_info, calibrations
        )
        two_views === nothing || v < Verbosity.STANDARD ||
            _save_two_view_figures(dir, sample_slices2, sample_roi2_x, sample_roi2_y, sample_roi_frames, cfg.boxer.boxsize, sample_abs_frames, view_differences, two_views)

        if v >= Verbosity.DEBUG && !isempty(sample_movie_stacks)
            _write_detection_frame_movies(
                dir, sample_movie_stacks, sample_abs_frames, sample_movie_starts,
                something(cfg.movie_fps, 20.0), v
            )
        end

        if checkpoint >= Checkpoint.EXPENSIVE
            _save_step_smld(dir, smld; filename = "smld_raw.h5")
        end
    end

    threshold = v >= Verbosity.PROGRESS ? _threshold_over_noise(cfg.boxer, camera, emitters) : nothing
    threshold !== nothing && !(_LOW_THRESHOLD <= threshold.times <= _HIGH_THRESHOLD) &&
        @info "  detection threshold: $(_threshold_text(threshold))"

    v >= Verbosity.PROGRESS && @info "  -> $total_fits fits from $total_rois ROIs across $n_datasets_val datasets ($(round(t, digits = 2))s)"

    return (smld, detect_info)
end

"""
    detectfit(images::AbstractArray{<:Real,3}, camera, cfg; kwargs...) -> (smld, info)

Convenience method for a single image stack. Wraps into a 1-element vector.
"""
function detectfit(images::AbstractArray{<:Real, 3}, camera::SMLMCore.AbstractCamera, cfg::DetectFitConfig; kwargs...)
    return detectfit([images], camera, cfg; kwargs...)
end
detectfit(images::_StackPair, camera::SMLMCore.AbstractCamera, cfg::DetectFitConfig; kwargs...) = detectfit(map(stack -> [stack], images), camera, cfg; kwargs...)

"""
    detectfit(camera, cfg; kwargs...) -> (smld, info)

File-based detectfit. Loads image data from `cfg.path` or `cfg.paths` as `[y, x]` then
frame (see [`DetectFitConfig`](@ref)).
Each data source is loaded one at a time for memory efficiency.
"""
function detectfit(
        camera::SMLMCore.AbstractCamera, cfg::DetectFitConfig;
        outdir::Union{String, Nothing} = nothing,
        step_number::Int = 1,
        verbose::Int = Verbosity.STANDARD,
        checkpoint::Int = Checkpoint.EXPENSIVE
    )
    return _detectfit_files(camera, cfg, false; outdir, step_number, verbose, checkpoint)
end

# With `own_calibration`, each file is fitted with the calibration it holds, and `camera` is that of the first one.
function _detectfit_files(camera, cfg::DetectFitConfig, own_calibration::Bool; outdir, step_number, verbose, checkpoint)
    (cfg.path !== nothing || cfg.paths !== nothing) || throw(ArgumentError("File-based detectfit requires path or paths in config"))
    cfg = _resolve_psf(cfg, camera)
    sources = _resolve_file_sources(cfg)

    # Apply dataset selection (Option C: uniform across all source modes)
    selected_indices = cfg.datasets === nothing ? nothing : collect(cfg.datasets)
    sources = _select_sources(sources, cfg.datasets)

    v = verbose
    dir = step_outdir(outdir, step_number, cfg)
    n_datasets_val = length(sources)

    v >= Verbosity.PROGRESS && @info "[$step_number] $(step_name(cfg)) [file-based]" n_datasets = n_datasets_val psf_model = _model_name(cfg.fitter.psf_model)
    paths = [s.path for s in sources]
    own_calibration = own_calibration && length(unique(paths)) > 1
    problem = own_calibration ? "" : _calibration_problem(camera, [s.path for s in sources if s.format === :mic])
    isempty(problem) || @warn "detectfit: $problem"

    # Lazy per-dataset load: the generator loads one stack at a time as the core
    # iterates, so only a single dataset is resident in memory at once.
    sources2, camera2_of = _second_sources(cfg, own_calibration || cfg.camera === nothing)
    sources2 === nothing || length(sources2) == length(sources) ||
        throw(ArgumentError("TwoViewConfig.paths2: the files of view 2 hold $(length(sources2)) datasets, those of view 1 $(length(sources))"))
    image_stacks = sources2 === nothing ? (_load_source(source, v) for source in sources) :
        ((_load_source(a, v), _load_source(b, v)) for (a, b) in zip(sources, sources2))
    return _detectfit_core(
        image_stacks, camera, cfg; outdir = outdir, dir = dir, v = v, checkpoint = checkpoint,
        n_datasets_val = n_datasets_val, selected_indices = selected_indices, from_file = true,
        camera_of = own_calibration ? _file_cameras(cfg, paths, camera) : nothing, camera2_of
    )
end

# The files of view 2 when it has a camera of its own, and that camera for each dataset: the one given, or the calibration in each
# file. `nothing` twice when both views are on one camera.
function _second_sources(cfg::DetectFitConfig, from_calibration::Bool)
    (cfg.views === nothing || (cfg.views.paths2 === nothing && cfg.views.camera2 === nothing)) && return nothing, nothing
    files = cfg.views.paths2
    files === nothing && throw(ArgumentError("TwoViewConfig has a camera for view 2, but no files of it: give paths2"))
    other = DetectFitConfig(;
        (f => getfield(cfg, f) for f in fieldnames(DetectFitConfig) if !(f in (:path, :paths, :views)))...,
        path = cfg.path === nothing ? nothing : only(files), paths = cfg.paths === nothing ? nothing : files
    )
    sources = _select_sources(_resolve_file_sources(other), cfg.datasets)
    cfg.views.camera2 === nothing || return sources, Returns(cfg.views.camera2)
    from_calibration && cfg.pixel_size !== nothing || throw(ArgumentError("TwoViewConfig.paths2 needs camera2, the camera of view 2"))
    paths = [s.path for s in sources]
    return sources, _file_cameras(cfg, paths, _camera_from_file(cfg, first(paths)))
end

# The camera of each dataset, built from the calibration in its own file, `paths[ds]`. Every file is looked at before the
# first fit: one without a usable calibration is fitted with the first one's, which a warning says, and one with images
# of another size stops the run. Only the last camera is kept: the maps of many files with a large sensor fill the memory.
function _file_cameras(cfg::DetectFitConfig, paths, first_camera)
    first_path, first_size = first(paths), _n_pixels(first_camera)
    unusable = String[]
    for path in unique(paths)
        path == first_path && continue
        camera, reason = try
            c = _camera_from_file(cfg, path)
            _has_usable_pixel(c) ? (c, "") : (nothing, "none of its pixels has a usable gain")
        catch err
            err isa InterruptException && rethrow()
            nothing, sprint(showerror, err)
        end
        images = camera === nothing ? _image_size(path) : _n_pixels(camera)
        images == first_size || throw(
            ArgumentError(
                "DetectFitConfig.paths: the images of $path are $(join(images, " x ")) pixels (height x width), those of $first_path " *
                    "$(join(first_size, " x ")). Datasets of one analysis share a field; analyze these files on their own."
            )
        )
        camera === nothing || continue
        push!(unusable, path)
        @warn "detectfit: $(basename(path)) is fitted with the calibration of $(basename(first_path)), because its own cannot be used: $reason"
    end
    current, camera = first_path, first_camera
    return function (ds)
        path = paths[ds] in unusable ? first_path : paths[ds]
        path == current || ((current, camera) = (path, path == first_path ? first_camera : _camera_from_file(cfg, path)))
        return camera
    end
end
_n_pixels(camera) = (length(camera.pixel_edges_y) - 1, length(camera.pixel_edges_x) - 1)
_has_usable_pixel(c) = any(((g, r),) -> isfinite(g) && g > 0 && isfinite(r) && r > 0, zip(c.gain, c.readnoise))

# A read noise of 0 in a map belongs to a pixel whose counts never changed in the calibration. Detection refuses it, so the pixel is marked dead.
_mark_stuck_pixels(camera) = camera
function _mark_stuck_pixels(c::SCMOSCamera{T}) where {T}
    stuck = iszero.(c.readnoise)
    (any(stuck) && !all(stuck)) || return c
    return SCMOSCamera{T}(c.pixel_edges_x, c.pixel_edges_y, c.offset, ifelse.(stuck, zero(T), c.gain), c.readnoise, c.qe)
end

function _image_size(path)
    info = Logging.with_logger(() -> load_mic_h5_info(path), Logging.NullLogger())
    return (info.height, info.width)
end

# The median of a calibration value over the pixels where it is finite and larger than `above`.
_usual_value(v; above = -Inf) = (w = filter(x -> isfinite(x) && x > above, vec(collect(v))); isempty(w) ? NaN : Float64(median(w)))

# The usual gain (electrons per count) and offset (counts) of the calibration in a MIC file; `nothing` when it holds none,
# none that can be read, or a placeholder (offset 0 and gain 1, or a gain of 0). An unusable calibration is a reason to
# give a camera, so this never throws.
function _file_calibration(path)
    maps = try
        SMLMio.load_mic_h5_calibration(path)
    catch err
        err isa InterruptException && rethrow()
        return nothing
    end
    counts, offset = _usual_value(maps.gain), _usual_value(maps.offset)
    isfinite(offset) && counts > 0 && !(offset == 0 && counts == 1) || return nothing
    return (gain = 1 / counts, offset = offset)
end

# How far the gain (as a share) and offset (in counts) of a file's calibration may lie from the camera's before the
# difference is worth a warning. Choices.
const _SAME_GAIN = 0.02
const _SAME_OFFSET = 5.0

# What to say when a camera is used for files that hold another calibration; empty when they agree or hold none.
function _calibration_problem(camera, paths)
    _takes_photons(camera) && return ""      # _counts_problem speaks about these
    gain, offset = _usual_value(camera.gain), _usual_value(camera.offset)
    r(x) = round(x, sigdigits = 3)
    differ = String[]
    for path in unique(paths)
        own = _file_calibration(path)
        own === nothing && continue
        found = String[]
        ratio, light = gain / own.gain, (own.offset - offset) * gain
        abs(ratio - 1) > _SAME_GAIN && push!(found, "gain $(r(own.gain)), so photons come out $(r(ratio)) times as many as with it")
        abs(own.offset - offset) > _SAME_OFFSET &&
            push!(found, "offset $(r(own.offset)), so the background comes out $(r(abs(light))) photoelectrons per pixel $(light > 0 ? "higher" : "lower") than with it")
        isempty(found) || push!(differ, "$(basename(path)) holds $(join(found, " and "))")
    end
    isempty(differ) && return ""
    more = length(differ) > 3 ? "; and $(length(differ) - 3) more files" : ""
    return "the camera (gain $(r(gain)) electrons per count, offset $(r(offset)) counts, medians) is not that of the calibration in the images' files: " *
        "$(join(first(differ, 3), "; "))$more. If the files are right, analyze(DetectFitConfig(paths = ..., pixel_size = ..., qe = ...)), without images " *
        "or camera, fits each with its own calibration."
end

# ============================================================
# Camera injection helper
# ============================================================

"""
    _inject_camera(cfg::DetectFitConfig, camera::AbstractCamera) -> DetectFitConfig

Inject camera into DetectFitConfig if not already set. Used by AnalysisConfig pipeline.

Throws `ArgumentError` if `cfg.pixel_size`/`cfg.qe` were also set: in an `AnalysisConfig`
pipeline the camera always comes from `AnalysisConfig.camera`, so `_auto_camera`'s MIC-H5
auto-build (which those fields drive) never runs and they would otherwise be silently
ignored. Build the camera with `build_camera_from_mic_h5(path; pixel_size, qe)` and pass
it to `AnalysisConfig(...; camera=...)` instead.
"""
function _inject_camera(cfg::DetectFitConfig, camera::SMLMCore.AbstractCamera)
    if cfg.camera !== nothing
        differ = _camera_differences(cfg.camera, camera)
        isempty(differ) || @warn "DetectFitConfig has its own camera, which differs from AnalysisConfig's in $(join(differ, ", ", " and ")). The fit uses " *
            "DetectFitConfig's, which the detection step's config.toml records; the run's config.toml records AnalysisConfig's"
        return cfg
    end
    if cfg.pixel_size !== nothing || cfg.qe != 1.0
        throw(
            ArgumentError(
                "DetectFitConfig.pixel_size/qe have no effect in an AnalysisConfig pipeline: " *
                    "the camera comes from AnalysisConfig.camera, not from DetectFitConfig's own " *
                    "auto-camera build. Build it yourself with " *
                    "build_camera_from_mic_h5(path; pixel_size=$(cfg.pixel_size), qe=$(cfg.qe)) " *
                    "and pass it as AnalysisConfig(...; camera=...)."
            )
        )
    end
    return DetectFitConfig(; camera = camera, [f => getfield(cfg, f) for f in fieldnames(DetectFitConfig) if f != :camera]...)
end

# What two cameras differ in, in words; empty when a fit gives the same with both.
function _camera_differences(a, b)
    a === b && return String[]
    value(camera, f) = hasproperty(camera, f) ? getproperty(camera, f) : nothing
    # A map of one value is that value, and Float32 and Float64 round differently.
    function same(x, y)
        (x === nothing || y === nothing) && return x === y
        x isa AbstractArray && y isa AbstractArray && size(x) != size(y) && return false
        return all(isapprox.(x, y; rtol = 1.0e-4, nans = true))
    end
    names = (:pixel_edges_x => "pixels", :pixel_edges_y => "pixels", :offset => "offset", :gain => "gain", :readnoise => "read noise", :qe => "quantum efficiency")
    return unique(name for (f, name) in names if !same(value(a, f), value(b, f)))
end

"""
    _auto_camera(cfg::DetectFitConfig, n_stacks = nothing) -> AbstractCamera

Resolve camera from DetectFitConfig. Uses cfg.camera if set, otherwise builds it, when
pixel_size is provided, from the calibration in the MIC H5 file of the first selected dataset.
`n_stacks` is the number of image stacks when they are given in memory.
"""
function _auto_camera(cfg::DetectFitConfig, n_stacks = nothing)
    cfg.camera !== nothing && return cfg.camera
    cfg.pixel_size === nothing && throw(ArgumentError("DetectFitConfig requires camera or pixel_size for auto-camera from MIC H5"))
    cfg.path === nothing && cfg.paths === nothing && throw(ArgumentError("Auto-camera requires path or paths in DetectFitConfig"))
    return _camera_from_file(cfg, cfg.path !== nothing ? cfg.path : first(_dataset_files(cfg, n_stacks)))
end

# The files of the selected datasets. Stacks in memory belong to the files one by one when there are as many; otherwise
# nothing says which belongs to which, and the first file stands for all. A dataset out of range has its own error later.
function _dataset_files(cfg::DetectFitConfig, n_stacks = nothing)
    something(n_stacks, length(cfg.paths)) == length(cfg.paths) || return cfg.paths[1:1]
    chosen = cfg.datasets === nothing ? eachindex(cfg.paths) : filter(in(eachindex(cfg.paths)), cfg.datasets)
    return isempty(chosen) ? cfg.paths[1:1] : cfg.paths[chosen]
end

function _camera_from_file(cfg::DetectFitConfig, path)
    format = cfg.h5_format == :auto ? detect_h5_format(path) : cfg.h5_format
    format == :mic || throw(ArgumentError("Auto-camera from H5 only supported for :mic format, got :$format"))
    return build_camera_from_mic_h5(path; pixel_size = cfg.pixel_size, qe = cfg.qe)
end

# ============================================================
# analyze() dispatch methods
# ============================================================

_step_summary(info::DetectFitInfo) = Dict{Symbol, Any}(
    :n_datasets => info.n_datasets,
    :n_rois => info.n_rois,
    :n_fits => info.n_fits,
    :n_frames_per_dataset => info.n_frames_per_dataset,
    :n_nonfinite => info.n_nonfinite,
    :n_out_of_field => info.n_out_of_field
)

"""
    analyze(data, cfg::DetectFitConfig; outdir, step_number, verbose, checkpoint) -> (smld, StepInfo)

Run combined detection and fitting. Camera must be set in `cfg.camera`.
"""
function analyze(
        data::Union{Vector{<:AbstractArray{<:Real, 3}}, _ImagePair}, cfg::DetectFitConfig;
        outdir = nothing, step_number::Int = 1, verbose::Int = Verbosity.STANDARD,
        checkpoint::Int = Checkpoint.EXPENSIVE
    )
    n_stacks = length(data isa _ImagePair ? first(data) : data)
    camera = _auto_camera(cfg, n_stacks)
    if cfg.camera === nothing && cfg.paths !== nothing
        problem = _calibration_problem(camera, _dataset_files(cfg, n_stacks))
        isempty(problem) || @warn "detectfit: $problem"
    end
    t = @elapsed (smld, detect_info) = detectfit(
        data, camera, cfg;
        outdir = outdir, step_number = step_number, verbose = verbose, checkpoint = checkpoint
    )
    return (smld, StepInfo(step_number, cfg, t, _step_summary(detect_info); info = detect_info))
end

function analyze(
        images::AbstractArray{<:Real, 3}, cfg::DetectFitConfig;
        outdir = nothing, step_number::Int = 1, verbose::Int = Verbosity.STANDARD,
        checkpoint::Int = Checkpoint.EXPENSIVE
    )
    return analyze([images], cfg; outdir = outdir, step_number = step_number, verbose = verbose, checkpoint = checkpoint)
end
analyze(images::_StackPair, cfg::DetectFitConfig; kwargs...) = analyze(map(stack -> [stack], images), cfg; kwargs...)

"""File-based dispatch for pipeline use: `analyze(nothing, DetectFitConfig(path=...))`.
Routes to file-based `analyze(cfg::DetectFitConfig)` when no data is provided."""
analyze(
    ::Nothing, cfg::DetectFitConfig;
    outdir = nothing, step_number::Int = 1, verbose::Int = Verbosity.STANDARD,
    checkpoint::Int = Checkpoint.EXPENSIVE
) =
    analyze(cfg; outdir = outdir, step_number = step_number, verbose = verbose, checkpoint = checkpoint)

"""
    analyze(cfg::DetectFitConfig; outdir, step_number, verbose, checkpoint) -> (smld, StepInfo)

File-based detection and fitting. Requires `cfg.path` or `cfg.paths` and `cfg.camera`.
Files load as `[y, x]` then frame, the camera's maps are `(ny, nx)` (see
[`DetectFitConfig`](@ref)).
"""
function analyze(
        cfg::DetectFitConfig;
        outdir = nothing, step_number::Int = 1, verbose::Int = Verbosity.STANDARD,
        checkpoint::Int = Checkpoint.EXPENSIVE
    )
    camera = _auto_camera(cfg)
    t = @elapsed (smld, detect_info) = _detectfit_files(
        camera, cfg, cfg.camera === nothing;
        outdir = outdir, step_number = step_number, verbose = verbose, checkpoint = checkpoint
    )
    return (smld, StepInfo(step_number, cfg, t, _step_summary(detect_info); info = detect_info))
end

# ============================================================
# File source resolution
# ============================================================

"""
Resolve file-based sources from config options.

Returns a vector of NamedTuples describing each dataset to load.
Dataset count is determined from the data structure, not from a config field.
"""
function _resolve_file_sources(cfg::DetectFitConfig)
    # Multiple files: one per dataset
    if cfg.paths !== nothing
        format = cfg.h5_format == :auto ? detect_h5_format(cfg.paths[1]) : cfg.h5_format
        return [(path = p, frame_range = nothing, format = format) for p in cfg.paths]
    end

    # Must have single path
    cfg.path === nothing && throw(ArgumentError("Must specify path or paths"))

    # Detect format
    format = cfg.h5_format == :auto ? detect_h5_format(cfg.path) : cfg.h5_format

    # Explicit frame ranges
    if cfg.dataset_frames !== nothing
        return [(path = cfg.path, frame_range = r, format = format) for r in cfg.dataset_frames]
    end

    # MIC format: auto-detect blocks, each block is a dataset
    if format == :mic
        info = load_mic_h5_info(cfg.path)
        return [(path = cfg.path, block = ds, format = format) for ds in 1:info.n_blocks]
    end

    # Single dataset (SMART format or MIC with single block)
    return [(path = cfg.path, frame_range = nothing, format = format)]
end

"""
Apply `cfg.datasets` selection to a resolved source list. Bounds-checks and
returns the selected subset in the order given. Pass-through when `cfg.datasets`
is `nothing`.
"""
function _select_sources(sources::AbstractVector, sel::Union{AbstractVector{Int}, Nothing})
    sel === nothing && return sources
    n = length(sources)
    for i in sel
        (1 <= i <= n) || throw(ArgumentError("DetectFitConfig.datasets contains index $i, valid range is 1:$n"))
    end
    return sources[sel]
end

"""Load images from a data source"""
function _load_source(source, v)
    return if source.format == :smart
        if source.frame_range === nothing
            data, _ = smart_h5_to_array(source.path)
            return data
        else
            # Load specific frame range from SMART H5
            load_smart_h5(source.path; frame_range = source.frame_range)
        end
    elseif source.format == :mic
        if haskey(source, :block)
            # Block-based loading (efficient for MIC format). A one-frame block stored as a
            # 2-D dataset comes back as a Matrix; the fit takes [y, x, frame] stacks.
            block = load_mic_h5_block(source.path, source.block)
            return ndims(block) == 2 ? reshape(block, size(block)..., 1) : block
        elseif source.frame_range === nothing
            # Load all frames
            images, _ = load_mic_h5(source.path)
            return images
        else
            images, _ = load_mic_h5(source.path; frame_range = source.frame_range)
            return images
        end
    else
        throw(ArgumentError("Unknown H5 format: $(source.format)"))
    end
end

# ============================================================
# Output functions
# ============================================================

"""
    _write_detection_frame_movies(dir, stacks, abs_frames, fps, v)

DEBUG-verbosity output. For each detection-overlay gallery frame, write a short realtime
MP4 of the raw camera frames. `stacks[k]` is a (H, W, ~100)-frame window containing gallery
frame `abs_frames[k]` (same order as the overlay panel). Contrast is ONE global linear
stretch over the whole 100-frame window: black point = 0.1st percentile (0.001), white point =
99.9th percentile (0.999) of all pixels in the window. Played at `fps` (realtime = 1/exposure).
A label (frame / fps / stretch percentiles / black-white values) is burned into each frame.
Files: `dir/frame_movies/detection_frame_<gallery_frame>.mp4`. Requires `ffmpeg` on PATH.
"""
function _write_detection_frame_movies(dir, stacks, abs_frames, start_frames, fps, v)
    ffmpeg = Sys.which("ffmpeg")
    if ffmpeg === nothing
        v >= Verbosity.PROGRESS && @warn "ffmpeg not found on PATH; skipping detection frame movies"
        return
    end
    mdir = joinpath(dir, "frame_movies"); mkpath(mdir)
    lo_pct, hi_pct = 0.001, 0.999             # global black / white percentile points
    font = ""                                  # monospace font for the burned-in label (optional)
    for fc in (
            "/usr/share/fonts/truetype/dejavu/DejaVuSansMono.ttf",
            "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf",
        )
        isfile(fc) && (font = fc; break)
    end
    for (k, stack) in enumerate(stacks)
        absf = abs_frames[k]
        h, w, nf = size(stack)
        stack = map(x -> isfinite(x) ? Float32(x) : 0.0f0, stack)      # a dead pixel can hold any number
        flat = vec(stack)
        vmin = Float32(quantile(flat, lo_pct))   # black point
        vmax = Float32(quantile(flat, hi_pct))   # white point
        vmax <= vmin && (vmax = vmin + 1.0f0)
        fn = joinpath(mdir, "detection_frame_$(absf).mp4")
        # burned-in label: per-frame ABSOLUTE frame # (eif: start + output-frame n) / realtime fps /
        # stretch percentiles / black-white values
        wstart = start_frames[k]
        label = "frame %{eif\\:$(wstart)+n\\:d}  $(round(Int, fps))fps  stretch $(lo_pct)-$(hi_pct)  black $(round(Int, vmin)) white $(round(Int, vmax))"
        vf = isempty(font) ? "format=yuv420p" :
            "format=yuv420p,drawtext=fontfile=$font:text='$label':x=10:y=10:fontsize=14:fontcolor=white:box=1:boxcolor=black@0.5:boxborderw=5"
        # raw gray frames piped to ffmpeg; -framerate sets realtime playback; even dims (500x500) ok for yuv420p
        cmd = `$ffmpeg -y -loglevel error -f rawvideo -pixel_format gray -video_size $(w)x$(h) -framerate $(fps) -i pipe:0 -an -vf $vf -c:v libx264 -crf 18 -movflags +faststart $fn`
        try
            open(cmd, "w") do io
                for fr in 1:nf
                    sl = @view stack[:, :, fr]
                    scaled = clamp.((Float32.(sl) .- vmin) ./ (vmax - vmin), 0.0f0, 1.0f0)
                    bytes = round.(UInt8, scaled .* 255.0f0)        # H×W
                    write(io, vec(permutedims(bytes)))            # row-major (W per row) for ffmpeg rawvideo
                end
            end
            v >= Verbosity.DETAILED && @info "    movie: $(basename(fn)) ($nf frames @ $(round(fps, digits = 1)) fps)"
        catch err
            v >= Verbosity.PROGRESS && @warn "    failed to write $(basename(fn))" exception = err
        end
    end
    return v >= Verbosity.PROGRESS && @info "  wrote $(length(stacks)) detection frame movie(s) -> $mdir"
end

function _save_detectfit_outputs!(
        dir, outdir, smld, camera, cfg, v, t, n_rois, n_fits,
        n_datasets, n_frames_per_dataset,
        sample_images, sample_roi_batch, sample_original_frames,
        detect_info, calibrations
    )
    mkpath(dir)
    # The filter draws its boxes on these images: those of an earlier run must not stay when this one saves none.
    outdir === nothing || rm(joinpath(cache_dir(outdir), _SAMPLE_CACHE); force = true)
    _save_config!(dir, cfg)
    open(joinpath(dir, "config.toml"), "a") do io
        _write_camera!(io, camera)
        isempty(calibrations) && return
        println(io, "# The camera of the first dataset. Each file was fitted with the calibration it holds; their medians by dataset:")
        foreach(f -> println(io, "$(f)_by_dataset = $(_toml_value(getproperty.(calibrations, f)))"), fieldnames(eltype(calibrations)))
    end

    # Write DetectFit totals, then append upstream per-dataset info sections.
    _save_info!(dir, detect_info)
    detect_info.two_views === nothing || _save_info!(dir, detect_info.two_views; section = "two_views")
    all_boxes_info, all_fit_info = detect_info.boxes_info, detect_info.fit_info
    n_ds = length(all_boxes_info)
    if n_ds == 1
        _save_info!(dir, all_boxes_info[1]; section = "boxes_info")
        _save_info!(dir, all_fit_info[1]; section = "fit_info")
    else
        for i in 1:n_ds
            _save_info!(dir, all_boxes_info[i]; section = "boxes_info_$i")
            _save_info!(dir, all_fit_info[i]; section = "fit_info_$i")
        end
    end

    return if v >= Verbosity.STANDARD
        _write_detectfit_stats(dir, smld, cfg, t, n_rois, n_fits, n_datasets, n_frames_per_dataset; n_out_of_field = detect_info.n_out_of_field, n_nonfinite = detect_info.n_nonfinite, n_converged = sum(i -> i.n_converged, all_fit_info), width_stats = detect_info.width_stats, gain_check = detect_info.gain_check, two_views = detect_info.two_views)

        # Generate detection overlay and save sample cache for filter step
        if sample_images !== nothing && sample_roi_batch !== nothing
            box_colors = fill(:yellow, length(sample_roi_batch))
            _save_box_overlay(
                dir, "detection_overlay.png", sample_images, sample_roi_batch, box_colors;
                title_prefix = "Detection Frame", frame_labels = sample_original_frames
            )

            _save_detectfit_sample_cache(outdir, smld, sample_images, sample_roi_batch, sample_original_frames)
        end

        _save_loc_per_frame(dir, smld; title = "Localizations per Frame (raw fits)")
    end
end

const _SAMPLE_CACHE = "detectfit_samples.jld2"

function _write_detectfit_stats(dir, smld, cfg, t, n_rois, n_fits, n_datasets, n_frames_per_dataset; n_out_of_field = 0, n_nonfinite = 0, n_converged = nothing, width_stats = nothing, gain_check = nothing, two_views = nothing)
    emitters = smld.emitters
    n = length(emitters)

    photons = [e.photons for e in emitters]
    bg = [e.bg for e in emitters]
    σ_x = [e.σ_x for e in emitters]
    σ_y = [e.σ_y for e in emitters]
    pvalue = [e.pvalue for e in emitters]

    # Calculate photobleaching rate from localizations per frame (absolute frames)
    bleach_result = _estimate_bleaching_rate(_loc_per_frame(smld)...)

    filepath = joinpath(dir, "stats.md")
    return open(filepath, "w") do io
        println(io, "# DetectFit Statistics\n")
        println(io, "## Summary")
        println(io, "- **Datasets**: $n_datasets")
        println(io, "- **Frames/dataset**: $n_frames_per_dataset")
        println(io, "- **ROIs detected**: $n_rois")
        println(io, "- **Fits**: $n_fits")
        n_converged === nothing || println(io, "- **Fits that converged**: $n_converged")
        println(io, "- **Fits without a finite result removed**: $n_nonfinite")
        println(io, "- **Out-of-field fits removed**: $n_out_of_field")
        println(io, "- **Time**: $(round(t, digits = 2))s ($(round(n_fits / t / 1000, digits = 1))k fits/s)")

        # Photobleaching rate (observed)
        if bleach_result !== nothing
            println(io, "")
            println(io, "## Photobleaching (from loc/frame decay)")
            println(io, "- **Model**: N(t) = a + b*exp(-k*t)")
            println(io, "- **k_observed**: $(round(bleach_result.k_bleach, sigdigits = 3)) /frame")
            println(io, "- **Half-life**: $(round(bleach_result.half_life, digits = 0)) frames")
            2 * bleach_result.half_life > length(bleach_result.valid_frames) &&
                println(io, "  - The movie is shorter than two half-lives, so a slower decay to a lower level describes it nearly as well: the true half-life can be several times longer.")
            println(io, "- **a (offset)**: $(round(bleach_result.offset, sigdigits = 3)) loc/frame")
            println(io, "- **b (amplitude)**: $(round(bleach_result.N_0, sigdigits = 3)) loc/frame")
            println(io, "- **R^2**: $(round(bleach_result.r_squared, digits = 3))")
            println(io, "")
            println(io, "*Note: k_observed = k_bleach * P_on. For GenericFluor, divide by duty cycle.*")
        end

        println(io, "")
        println(io, "## Detection Parameters")
        println(io, "- boxsize: $(cfg.boxer.boxsize)")
        println(io, "- min_photons: $(cfg.boxer.min_photons)")
        println(io, "- psf_sigma: $(cfg.boxer.psf_sigma)")
        threshold = _threshold_over_noise(cfg.boxer, smld.camera, emitters)
        threshold === nothing || println(io, "- detection threshold: $(_threshold_text(threshold))")
        println(io, "")
        println(io, "## Fit Parameters")
        println(io, "- psf_model: $(_model_name(cfg.fitter.psf_model))")
        println(io, "- iterations: at most $(cfg.fitter.iterations)")
        cfg.gain === :uniform && println(io, "- gain: one for all pixels")
        gain_check === nothing || println(io, "- gain map: $(_gain_check_text(gain_check))$(_does_harm(gain_check) ? ". **The map does not fit the images.** $_GAIN_ADVICE" : "")")
        cfg.psf_file === nothing || println(io, "- psf_file: $(cfg.psf_file)")
        two_views === nothing || _write_two_views(io, two_views)
        if isempty(emitters)
            println(io, "\nNo localizations remain after fit cleanup.")
            return
        end
        println(io, "")
        println(io, "## Distributions\n")
        println(io, "| Parameter | Median | 5% | 95% |")
        println(io, "|-----------|--------|-----|-----|")
        println(io, "| Photons | $(round(median(photons), digits = 0)) | $(round(quantile(photons, 0.05), digits = 0)) | $(round(quantile(photons, 0.95), digits = 0)) |")
        println(io, "| Background | $(round(median(bg), digits = 1)) | $(round(quantile(bg, 0.05), digits = 1)) | $(round(quantile(bg, 0.95), digits = 1)) |")
        println(io, "| σ_x (nm) | $(round(median(σ_x) * 1000, digits = 1)) | $(round(quantile(σ_x, 0.05) * 1000, digits = 1)) | $(round(quantile(σ_x, 0.95) * 1000, digits = 1)) |")
        println(io, "| σ_y (nm) | $(round(median(σ_y) * 1000, digits = 1)) | $(round(quantile(σ_y, 0.05) * 1000, digits = 1)) | $(round(quantile(σ_y, 0.95) * 1000, digits = 1)) |")
        if cfg.fitter.psf_model isa _TabulatedModel
            z, σ_z = [e.z for e in emitters], [e.σ_z for e in emitters]
            println(io, "| z (nm) | $(round(median(z) * 1000, digits = 0)) | $(round(quantile(z, 0.05) * 1000, digits = 0)) | $(round(quantile(z, 0.95) * 1000, digits = 0)) |")
            println(io, "| σ_z (nm) | $(round(median(σ_z) * 1000, digits = 1)) | $(round(quantile(σ_z, 0.05) * 1000, digits = 1)) | $(round(quantile(σ_z, 0.95) * 1000, digits = 1)) |")
        end
        println(io, "")
        println(io, "## P-value")
        pval_pass = sum(pvalue .> 0.001) / n
        println(io, "- pvalue > 0.001: $(round(100 * pval_pass, digits = 1))%")
        println(io, "- pvalue > 0.01: $(round(100 * sum(pvalue .> 0.01) / n, digits = 1))%")
        width_stats === nothing || _write_width_stats(io, width_stats)
    end
end

"""
Save sample frame data to pipeline cache for the filter step to generate fit_overlay.png.

Decomposes ROIBatch into plain arrays (avoids camera serialization issues with JLD2).
"""
function _save_detectfit_sample_cache(outdir, smld, sample_images, sample_roi_batch, sample_original_frames)
    return save_cache(
        outdir, _SAMPLE_CACHE;
        sample_images = sample_images,
        sample_roi_data = sample_roi_batch.data,
        sample_roi_x = sample_roi_batch.x_corners,
        sample_roi_y = sample_roi_batch.y_corners,
        sample_roi_frames = sample_roi_batch.frame_indices,
        sample_roi_size = sample_roi_batch.roi_size,
        sample_original_frames = sample_original_frames,
        n_frames = smld.n_frames,
        n_datasets = smld.n_datasets,
    )
end
