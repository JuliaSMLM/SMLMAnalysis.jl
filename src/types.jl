"""
Core types for the SMLMAnalysis pipeline.
"""

# ============================================================
# Verbosity Levels
# ============================================================
"""
    Verbosity

Output-detail levels for `analyze()` steps, used as integer constants (higher =
more output/artifacts). Compare with `verbose >= Verbosity.STANDARD`.

- `SILENT` (0): errors only
- `PROGRESS` (1): step names + counts
- `STANDARD` (2): + `stats.md` and basic figures
- `DETAILED` (3): + per-criterion filter and per-dataset drift tables
- `DEBUG` (4): + MP4s, frame-by-frame, heavy visualizations
"""
module Verbosity
    const SILENT = 0    # Errors only
    const PROGRESS = 1  # Step names + counts
    const STANDARD = 2  # + stats.md, basic figures
    const DETAILED = 3  # + per-criterion filter and per-dataset drift tables
    const DEBUG = 4     # + MP4, frame-by-frame, heavy viz
end

# ============================================================
# Checkpoint Levels (per-step SMLD persistence as HDF5 via save_smld)
# ============================================================
"""
    Checkpoint

Checkpoint level controls per-step SMLD persistence to disk for downstream
iteration without re-running upstream pipeline steps. Mirrors the `Verbosity`
pattern: a single integer level passed via `checkpoint=` kwarg or
`AnalysisConfig.checkpoint`. Each step's `analyze()` dispatch decides what
the level means for itself by inlining `if checkpoint >= Checkpoint.X` checks
(symmetric with how `verbose >= Verbosity.STANDARD` works).

# Levels
- `NONE = 0`: no SMLD checkpoints written
- `END = 1`: orchestrator writes only the final SMLD-producing step's output; if that
  step saves nothing into the run's `outdir` itself, the orchestrator saves its output
  as `smld.h5` in the step's directory
- `EXPENSIVE = 2` (default): expensive steps (DetectFit, FrameConnect, Drift, BaGoL)
  write their output SMLD; cheap filters do not
- `ALL = 3`: every SMLD-producing step writes its output

# Default
The default is `EXPENSIVE`. This guarantees that no expensive step ever runs
producing only image/diagnostic outputs — the SMLD is always on disk for
downstream iteration.
"""
module Checkpoint
    const NONE = 0   # no SMLD checkpoints
    const END = 1   # final SMLD step only (orchestrator handles)
    const EXPENSIVE = 2   # expensive steps + final (default)
    const ALL = 3   # every SMLD-producing step
end

"""
    _validate_verbose(v::Int) -> Int

Throw `ArgumentError` if `v` is outside `[Verbosity.SILENT, Verbosity.DEBUG]`.
Returns `v` unchanged otherwise, so it can be used inline.
"""
function _validate_verbose(v::Int)
    (Verbosity.SILENT <= v <= Verbosity.DEBUG) || throw(
        ArgumentError(
            "verbose=$v is outside the Verbosity range [$(Verbosity.SILENT), $(Verbosity.DEBUG)]"
        )
    )
    return v
end

"""
    _validate_checkpoint(cp::Int) -> Int

Throw `ArgumentError` if `cp` is outside `[Checkpoint.NONE, Checkpoint.ALL]`.
Returns `cp` unchanged otherwise, so it can be used inline.
"""
function _validate_checkpoint(cp::Int)
    (Checkpoint.NONE <= cp <= Checkpoint.ALL) || throw(
        ArgumentError(
            "checkpoint=$cp is outside the Checkpoint range [$(Checkpoint.NONE), $(Checkpoint.ALL)]"
        )
    )
    return cp
end

# ============================================================
# ROI Cropping - preserves physical coordinates
# ============================================================
"""
    crop_camera(camera::AbstractCamera, roi_x::UnitRange, roi_y::UnitRange)

Crop camera to specified pixel ROI while preserving physical coordinates.

Returns a new camera with:
- pixel_edges_x/y sliced to cover ROI (preserves original μm positions)
- For SCMOSCamera: offset/gain/readnoise/qe matrices cropped accordingly

# Arguments
- `camera`: Original camera
- `roi_x`: Pixel range in x (columns), e.g., 100:300
- `roi_y`: Pixel range in y (rows), e.g., 50:200

# Example
```julia
cam = IdealCamera(512, 512, 0.1)
cam_cropped = crop_camera(cam, 100:300, 50:200)
# cam_cropped.pixel_edges_x[1] = 10.0 μm (not 0!)
```
"""
function crop_camera(camera::SMLMCore.IdealCamera, roi_x::UnitRange{Int}, roi_y::UnitRange{Int})
    # Slice pixel edges (need +1 for edges)
    new_edges_x = camera.pixel_edges_x[roi_x.start:(roi_x.stop + 1)]
    new_edges_y = camera.pixel_edges_y[roi_y.start:(roi_y.stop + 1)]
    return SMLMCore.IdealCamera(new_edges_x, new_edges_y)
end

function crop_camera(camera::SMLMCore.SCMOSCamera, roi_x::UnitRange{Int}, roi_y::UnitRange{Int})
    # Slice pixel edges (need +1 for edges)
    new_edges_x = camera.pixel_edges_x[roi_x.start:(roi_x.stop + 1)]
    new_edges_y = camera.pixel_edges_y[roi_y.start:(roi_y.stop + 1)]

    # Helper to crop matrix or keep scalar
    function crop_param(param, roi_y, roi_x)
        return param isa Matrix ? param[roi_y, roi_x] : param
    end

    return SMLMCore.SCMOSCamera(
        new_edges_x,
        new_edges_y,
        crop_param(camera.offset, roi_y, roi_x),
        crop_param(camera.gain, roi_y, roi_x),
        crop_param(camera.readnoise, roi_y, roi_x),
        crop_param(camera.qe, roi_y, roi_x)
    )
end

"""
    crop_images(images::AbstractArray{T,3}, roi_x::UnitRange, roi_y::UnitRange) where T

Crop image stack to specified pixel ROI.

# Arguments
- `images`: 3D array (y, x, frames) - Julia convention: [row, col]
- `roi_x`: Pixel range in x (columns)
- `roi_y`: Pixel range in y (rows)
"""
function crop_images(images::AbstractArray{T, 3}, roi_x::UnitRange{Int}, roi_y::UnitRange{Int}) where {T}
    return images[roi_y, roi_x, :]
end

# ============================================================
# Step Configs - use AbstractSMLMConfig from SMLMCore
# ============================================================

"""
    AbstractMultiTargetStep <: AbstractSMLMConfig

Abstract supertype for steps that operate on `Vector{BasicSMLD}` in the
multi-target pipeline (composite rendering, cross-channel alignment, etc.).
"""
abstract type AbstractMultiTargetStep <: SMLMCore.AbstractSMLMConfig end

"""
    step_name(cfg::AbstractSMLMConfig) -> String

Derive step name from config type (e.g., `FilterConfig` → `"filter"`, `DriftConfig` → `"driftcorrect"`).
"""
step_name(cfg::SMLMCore.AbstractSMLMConfig) = lowercase(replace(string(nameof(typeof(cfg))), r"Config|Options" => ""))

# ============================================================
# StepInfo - typed step record
# ============================================================
"""
    StepInfo <: AbstractSMLMInfo

Record of a completed pipeline step, stored in AnalysisInfo.

# Fields
- `number::Int`: Step number in the pipeline
- `name::String`: Step name (derived from config type, e.g. `"filter"`)
- `config::AbstractSMLMConfig`: The config used for this step
- `timestamp::DateTime`: When the step completed
- `elapsed_s::Float64`: Elapsed time in seconds
- `summary::Dict{Symbol, Any}`: Summary statistics (counts, acceptance rates, etc.)
- `info::Union{AbstractSMLMInfo, Nothing}`: Typed upstream info struct (DriftInfo, FrameConnectInfo, etc.)
"""
struct StepInfo <: SMLMCore.AbstractSMLMInfo
    number::Int
    name::String
    config::SMLMCore.AbstractSMLMConfig
    timestamp::DateTime
    elapsed_s::Float64
    summary::Dict{Symbol, Any}
    info::Union{SMLMCore.AbstractSMLMInfo, Nothing}
end

function StepInfo(number::Int, cfg::SMLMCore.AbstractSMLMConfig, elapsed_s::Float64, summary::Dict{Symbol, Any}; info = nothing)
    return StepInfo(number, step_name(cfg), cfg, now(), elapsed_s, summary, info)
end

# ============================================================
# Native info structs for SMLMAnalysis-owned steps
# ============================================================

"""
    WidthStats

What the fitted widths of a movie say, for the detection report. Shares are between 0 and 1; a
value that cannot be measured is NaN.

- `set_width`: the `psf_sigma` that detection was set to, microns.
- `usual_width`: the width of a single molecule in each dataset, microns, as the filter
  `FilterConfig(psf_sigma = :single)` measures it; the mean of the two axes for a model with two
  widths. NaN for a dataset in which it was not found, and empty for fits without a free width.
- `wide`: share of fits that this filter would remove.
- `density`: active molecules per square micron per frame in the first, middle and last tenth of the
  frames. Counts the fits of usual width, measured to within 20 %. Above about 0.3, more and more
  molecules are fitted as one or missed, and the true density is higher.
- `n_isolated`: fits of usual width with no other fit within 8 widths in their frame.
- `isolated_low_pvalue`: share of them with a p-value below 0.001.
- `problem`: why the usual width was not found in some datasets, or may be too small; empty when it was found in all with precise widths.
"""
@kwdef struct WidthStats
    set_width::Float64 = NaN
    usual_width::Vector{Float64} = Float64[]
    wide::Float64 = NaN
    density::NTuple{3, Float64} = (NaN, NaN, NaN)
    n_isolated::Int = 0
    isolated_low_pvalue::Float64 = NaN
    problem::String = ""
end

"""
    GainMapCheck

Whether the camera's gain map explains the differences between neighboring pixels in the mean image of a movie.

- `n_frames`: frames in the mean.
- `spread`: how far a pixel's gain lies from that of its neighbors in the map, as a share (robust standard deviation).
- `with_map`, `one_gain`: how far a pixel lies from the mean of its eight neighbors, as a share of it (robust standard
  deviation), with the gain map and with one gain for all pixels. Alike where structure in the image outweighs the map.
- `slope`, `slope_error`: how much of the map the pixels confirm, and its standard error. 1 for a right map, 0 for one that
  says nothing about how they answer to light; below 1/2 the image is rougher with the map than without it.
- `added`: the roughness that the map adds, as a share; 0 where it takes some away.
"""
@kwdef struct GainMapCheck
    n_frames::Int
    spread::Float64
    with_map::Float64
    one_gain::Float64
    slope::Float64
    slope_error::Float64
    added::Float64
end

"""
    TwoViewInfo <: AbstractSMLMInfo

What the two views of a movie say about each other (`DetectFitInfo.two_views`).

- `n_both`, `n_view1`, `n_view2`: molecules found in both views, in view 1 only, and in view 2 only. All are fitted in both images.
- `n_outside`: molecules left out because their place in the other view lies outside it.
- `n_checked`: molecules found in both views whose position was also fitted in each view by itself, to check the registration.
- `shift_nm`, `shift_error_nm`: how far view 2 lies from where the registration puts it, in x and y at the middle of these molecules, and
  the standard error. NaN with fewer than 5 of them.
- `turn_mrad`, `scale_percent`: the same for a turn and for a scale. NaN with fewer than 20.
- `scatter`: how far single molecules lie from that, in units of their stated errors: 1 when these errors are right.
- `mismatch_nm`, `mismatch_error_nm`: the distance between the views that the registration leaves, rms over the field, and its error.
- `shift_by_dataset_nm`: the shift of each dataset, 2 rows (x, y), one column for each; NaN with fewer than 20 molecules.
- `share1`, `share1_psf`: the share of the light in view 1, the median over these molecules, and the one the PSF was learned with.
- `problem`: what is wrong with the registration; empty when nothing was noticed.
"""
@kwdef struct TwoViewInfo <: SMLMCore.AbstractSMLMInfo
    n_both::Int = 0
    n_view1::Int = 0
    n_view2::Int = 0
    n_outside::Int = 0
    n_checked::Int = 0
    shift_nm::NTuple{2, Float64} = (NaN, NaN)
    shift_error_nm::NTuple{2, Float64} = (NaN, NaN)
    turn_mrad::Float64 = NaN
    scale_percent::Float64 = NaN
    scatter::Float64 = NaN
    mismatch_nm::Float64 = NaN
    mismatch_error_nm::Float64 = NaN
    shift_by_dataset_nm::Matrix{Float64} = zeros(2, 0)
    share1::Float64 = NaN
    share1_psf::Float64 = NaN
    problem::String = ""
end

"""
    DetectFitInfo <: AbstractSMLMInfo

Info from combined detection and fitting step.

`selected_source_indices` records the original source slot indices when
`DetectFitConfig.datasets` selected a subset (e.g. `[1,2,3,5,7]` when a
corrupted block was skipped). `nothing` means no selection was applied and the
output datasets correspond 1:1 to the resolved source slots.

`n_nonfinite` counts fitted emitters dropped because a fit produced a non-finite
value (NaN/Inf) in one of its `AbstractFloat` fields (x, y, photons, bg, σ, ...).

`n_out_of_field` counts fitted emitters dropped because x or y lies beyond the
camera's first or last pixel edge. `n_fits` counts fits before these removals.

`width_stats` holds what the fitted widths say (a `SMLMAnalysis.WidthStats`): the usual width, the
share of fits wider than a single molecule, the density of active molecules over the movie, and the
p-value of isolated fits. `nothing` in results built without it.

`gain_check` says whether the camera's gain map fits the images (a `SMLMAnalysis.GainMapCheck`). `nothing` for a camera
without one.

`two_views` holds what the two views say about each other (a `SMLMAnalysis.TwoViewInfo`): how many molecules were found in
each, and whether the registration between them is right. `nothing` for one view.
"""
@kwdef struct DetectFitInfo <: SMLMCore.AbstractSMLMInfo
    boxes_info::Vector{SMLMBoxer.BoxesInfo}
    fit_info::Vector{GaussMLE.GaussMLEFitInfo}
    n_datasets::Int
    n_rois::Int
    n_fits::Int
    n_frames_per_dataset::Int
    elapsed_s::Float64
    selected_source_indices::Union{Vector{Int}, Nothing} = nothing
    n_nonfinite::Int = 0
    n_out_of_field::Int = 0
    width_stats::Union{WidthStats, Nothing} = nothing
    gain_check::Union{GainMapCheck, Nothing} = nothing
    two_views::Union{TwoViewInfo, Nothing} = nothing
end

# Back-compat constructors (older positional forms default newer fields)
DetectFitInfo(boxes_info, fit_info, n_datasets, n_rois, n_fits, n_frames_per_dataset, elapsed_s, selected_source_indices, n_nonfinite, n_out_of_field, width_stats, gain_check) =
    DetectFitInfo(boxes_info, fit_info, n_datasets, n_rois, n_fits, n_frames_per_dataset, elapsed_s, selected_source_indices, n_nonfinite, n_out_of_field, width_stats, gain_check, nothing)
DetectFitInfo(boxes_info, fit_info, n_datasets, n_rois, n_fits, n_frames_per_dataset, elapsed_s, selected_source_indices, n_nonfinite, n_out_of_field, width_stats) =
    DetectFitInfo(boxes_info, fit_info, n_datasets, n_rois, n_fits, n_frames_per_dataset, elapsed_s, selected_source_indices, n_nonfinite, n_out_of_field, width_stats, nothing)
DetectFitInfo(boxes_info, fit_info, n_datasets, n_rois, n_fits, n_frames_per_dataset, elapsed_s, selected_source_indices, n_nonfinite, n_out_of_field) =
    DetectFitInfo(boxes_info, fit_info, n_datasets, n_rois, n_fits, n_frames_per_dataset, elapsed_s, selected_source_indices, n_nonfinite, n_out_of_field, nothing)
DetectFitInfo(boxes_info, fit_info, n_datasets, n_rois, n_fits, n_frames_per_dataset, elapsed_s) =
    DetectFitInfo(boxes_info, fit_info, n_datasets, n_rois, n_fits, n_frames_per_dataset, elapsed_s, nothing, 0, 0)
DetectFitInfo(boxes_info, fit_info, n_datasets, n_rois, n_fits, n_frames_per_dataset, elapsed_s, selected_source_indices) =
    DetectFitInfo(boxes_info, fit_info, n_datasets, n_rois, n_fits, n_frames_per_dataset, elapsed_s, selected_source_indices, 0, 0)
DetectFitInfo(boxes_info, fit_info, n_datasets, n_rois, n_fits, n_frames_per_dataset, elapsed_s, selected_source_indices, n_nonfinite) =
    DetectFitInfo(boxes_info, fit_info, n_datasets, n_rois, n_fits, n_frames_per_dataset, elapsed_s, selected_source_indices, n_nonfinite, 0)

"""
    FilterInfo <: AbstractSMLMInfo

Info from quality filtering step.
"""
struct FilterInfo <: SMLMCore.AbstractSMLMInfo
    n_before::Int
    n_after::Int
    elapsed_s::Float64
end

"""
    DensityFilterInfo <: AbstractSMLMInfo

Info from density-based filtering step.
"""
struct DensityFilterInfo <: SMLMCore.AbstractSMLMInfo
    n_before::Int
    n_after::Int
    threshold::Int
    elapsed_s::Float64
end

"""
    IntensityFilterInfo <: AbstractSMLMInfo

Info from intensity-based multi-emitter rejection step.

# Fields
- `n_before::Int`: Emitter count before filtering
- `n_after::Int`: Emitter count after filtering
- `field_mode::Symbol`: Actual field mode used (`:uniform` or `:gaussian`, may fallback)
- `lambda_max_global::Float64`: Photon count at `rate_percentile` over all localizations (at
  least 1); `0.0` when there were fewer than 100 and the filter was skipped
- `field_params::Union{NamedTuple, Nothing}`: Gaussian field params `(A, x0, y0, w, bg)` or nothing
- `field_fit_r2::Float64`: R² of field fit (0.0 for uniform)
- `elapsed_s::Float64`: Elapsed time (s)
- `p2_estimate::Union{Float64, Nothing}`: Estimated double-emitter fraction; `nothing` when the
  photon counts do not support one (see `p2_method` of `IntensityFilterConfig`)
- `p2_tail_threshold::Float64`: Normalized threshold used for p₂ estimation
- `p2_tail_obs::Union{Float64, Nothing}`: Observed tail mass fraction above threshold
- `p2_tail_f2::Union{Float64, Nothing}`: Double-distribution tail mass fraction above threshold
- `p2_misfit::Union{Float64, Nothing}`: Misfit (χ² per degree of freedom) of the model behind the
  `:mixture` estimate, about 1 when it describes the counts; `nothing` when it was not fitted
"""
struct IntensityFilterInfo <: SMLMCore.AbstractSMLMInfo
    n_before::Int
    n_after::Int
    field_mode::Symbol
    lambda_max_global::Float64
    field_params::Union{NamedTuple, Nothing}
    field_fit_r2::Float64
    elapsed_s::Float64
    p2_estimate::Union{Float64, Nothing}
    p2_tail_threshold::Float64
    p2_tail_obs::Union{Float64, Nothing}
    p2_tail_f2::Union{Float64, Nothing}
    p2_misfit::Union{Float64, Nothing}
end

"""
    CompositeRenderInfo <: AbstractSMLMInfo

Info from a multi-channel composite render step.
"""
struct CompositeRenderInfo <: SMLMCore.AbstractSMLMInfo
    render_info::SMLMRender.RenderInfo
    strategy::Symbol
    zoom::Float64
    n_channels::Int
    elapsed_s::Float64
end

"""
    CrossAlignInfo <: AbstractSMLMInfo

Info from cross-channel alignment step.
"""
struct CrossAlignInfo <: SMLMCore.AbstractSMLMInfo
    align_info::SMLMDriftCorrection.AlignInfo
    shifts::Vector{Vector{Float64}}
    max_shift_nm::Float64
    elapsed_s::Float64
end

"""
    CrossCorrInfo <: AbstractSMLMInfo

Info from pair cross-correlation g(r) step.

# Fields
- `r::Vector{Float64}`: Bin centers (μm)
- `g::Vector{Float64}`: g(r) values
- `n_a::Int`: Localizations used from channel A (inside the field of B's camera where the two fields differ; with `edge_correction`, also inside its own)
- `n_b::Int`: Localizations used from channel B
- `area::Float64`: area of the field of channel B's camera (μm²)
- `r_max::Float64`: Maximum correlation distance (μm)
- `dr::Float64`: Bin width (μm)
- `channel_a::Symbol`: Label for channel A
- `channel_b::Symbol`: Label for channel B
- `elapsed_s::Float64`: Elapsed time (s)
"""
struct CrossCorrInfo <: SMLMCore.AbstractSMLMInfo
    r::Vector{Float64}
    g::Vector{Float64}
    n_a::Int
    n_b::Int
    area::Float64
    r_max::Float64
    dr::Float64
    channel_a::Symbol
    channel_b::Symbol
    elapsed_s::Float64
end

"""
    BaGoLInfo <: AbstractSMLMInfo

Info from BaGoL grouping step.

# Fields
- `n_locs_in::Int`: Input localization count
- `n_emitters::Int`: Output emitter count
- `compression::Float64`: Compression ratio (n_locs_in / n_emitters)
- `final_μ::Float64`: Final mean localizations per emitter
- `final_shape::Float64`: Final NegBin shape parameter
- `n_partitions::Int`: Number of spatial partitions used
- `diagnostics::SMLMBaGoL.BaGoLDiagnostics`: Full diagnostics for advanced use
"""
struct BaGoLInfo <: SMLMCore.AbstractSMLMInfo
    n_locs_in::Int
    n_emitters::Int
    compression::Float64
    final_μ::Float64
    final_shape::Float64
    n_partitions::Int
    tau_um::Float64                       # applied se_adjust τ̂ (μm); finder-by-default surfacing (SMLMBaGoL v0.3.5 se_adjust=:auto)
    diagnostics::SMLMBaGoL.BaGoLDiagnostics
end

# ============================================================
# AnalysisInfo - aggregated info from all steps (tuple-pattern)
# ============================================================
"""
    AnalysisInfo <: AbstractSMLMInfo

Aggregated metadata from all analysis steps, following the tuple-pattern.

# Fields
- `elapsed_s::Float64`: Total elapsed time in seconds
- `step_infos::Vector{StepInfo}`: Full step history with timing and config

Look up a step by name with the [`stepinfo`](@ref) / [`stepinfos`](@ref) accessors.
"""
struct AnalysisInfo <: SMLMCore.AbstractSMLMInfo
    elapsed_s::Float64
    step_infos::Vector{StepInfo}
end

AnalysisInfo() = AnalysisInfo(0.0, StepInfo[])

# ============================================================
# AnalysisResult - immutable result from analyze()
# ============================================================
"""
    AnalysisResult

Immutable result from `analyze()`. Replaces the old mutable `Analysis` struct.

# Fields
- `smld::BasicSMLD`: Final SMLD after all steps
- `smld_connected::Union{BasicSMLD, Nothing}`: Connected SMLD, captured AT the FrameConnect
  step (if one was run) — a snapshot of the pipeline state at that point, not updated by
  later steps. In the common ordering where FrameConnect precedes Drift, this is the
  pre-drift-correction SMLD, not the final one.
- `drift_model::Union{SMLMDriftCorrection.AbstractIntraInter, Nothing}`: Drift model (if driftcorrect was run)

# Access
```julia
(result, info) = analyze(image_stacks, config)
result.smld               # Final SMLD
result.drift_model        # Drift model for plotting
result.smld_connected     # Connected SMLD for track analysis
stepinfo(info, :driftcorrect).info # Step info from upstream packages
```
"""
struct AnalysisResult
    smld::SMLMCore.BasicSMLD
    smld_connected::Union{SMLMCore.BasicSMLD, Nothing}
    drift_model::Union{SMLMDriftCorrection.AbstractIntraInter, Nothing}
end

function Base.show(io::IO, r::AnalysisResult)
    n = length(r.smld.emitters)
    print(io, "AnalysisResult: $n localizations")
    return r.drift_model !== nothing && print(io, ", drift corrected")
end

# ============================================================
# AnalysisConfig - pipeline configuration (uniform interface)
# ============================================================
"""
    AnalysisConfig <: AbstractSMLMConfig

Complete description of an SMLM analysis pipeline.

The `steps` vector contains step configs — the ones `step_name`/`analyze` dispatch on
directly, e.g. `DetectFitConfig`, `FilterConfig`, `DriftConfig`, `RenderConfig` — both
SMLMAnalysis-owned (`FilterConfig`, `DensityFilterConfig`, …) and upstream ones taken as
pipeline steps (`DriftConfig`, `RenderConfig`, …). `BoxerConfig`/`GaussMLEConfig` are NOT
steps themselves; they nest inside `DetectFitConfig` (`boxer=...`, `fitter=...`), as the
example below shows. The pipeline executes steps in order.

# Fields
- `camera::AbstractCamera`: Camera model (required, no default)
- `steps::Vector{SMLMCore.AbstractSMLMConfig}`: Ordered pipeline steps
- `roi::Union{NamedTuple, Nothing}`: Optional ROI as `(x=100:300, y=50:200)` to crop images/camera
- `outdir::Union{String, Nothing}`: Output directory for results
- `verbose::Int`: Verbosity level (default: STANDARD)
- `checkpoint::Int`: Which steps save their localizations (an SMLD file) to `outdir`
  (default: `Checkpoint.EXPENSIVE`); figures and reports follow `verbose`

# Example
```julia
config = AnalysisConfig(
    camera = cam,
    steps = [
        DetectFitConfig(
            boxer=BoxerConfig(boxsize=7, psf_sigma=0.130, min_photons=200),
            fitter=GaussMLEConfig(psf_model=GaussianXYNBS())),
        FilterConfig(psf_sigma=:single, precision=(0.0, 0.05)),
        FrameConnectConfig(max_frame_gap=5),
        DriftConfig(degree=3, dataset_mode=:continuous, chunk_frames=2500),
        RenderConfig(zoom=20, colormap=:inferno),
    ],
    outdir = "output/",
)
(result, info) = analyze(image_stacks, config)
```
"""
@kwdef struct AnalysisConfig <: SMLMCore.AbstractSMLMConfig
    camera::SMLMCore.AbstractCamera
    steps::Vector{SMLMCore.AbstractSMLMConfig} = SMLMCore.AbstractSMLMConfig[]
    roi::Union{@NamedTuple{x::UnitRange{Int}, y::UnitRange{Int}}, Nothing} = nothing
    outdir::Union{String, Nothing} = nothing
    verbose::Int = Verbosity.STANDARD
    checkpoint::Int = Checkpoint.EXPENSIVE

    function AnalysisConfig(camera, steps, roi, outdir, verbose, checkpoint)
        _validate_verbose(verbose)
        _validate_checkpoint(checkpoint)
        new(camera, steps, roi, outdir, verbose, checkpoint)
    end
end

# Varargs constructor: AnalysisConfig(step1, step2, ...; camera=cam, outdir="out/")
function AnalysisConfig(steps::SMLMCore.AbstractSMLMConfig...; camera::SMLMCore.AbstractCamera, kwargs...)
    return AnalysisConfig(; camera = camera, steps = collect(SMLMCore.AbstractSMLMConfig, steps), kwargs...)
end

# ============================================================
# Pretty printing
# ============================================================

# Compact one-line config display. Registered per SMLMAnalysis-owned config type at
# the bottom of SMLMAnalysis.jl (after the step includes define those types), NOT on
# SMLMCore.AbstractSMLMConfig — dispatching Base.show on the upstream abstract type
# would be type piracy that restyles every config subtype across the ecosystem
# (FrameConnectConfig, DriftConfig, RenderConfig, DBSCANConfig, …).
function _show_config(io::IO, cfg)
    T = typeof(cfg)
    vals = [string(f, "=", getfield(cfg, f)) for f in fieldnames(T)]
    return print(io, "$(nameof(T))($(join(vals, ", ")))")
end

function Base.show(io::IO, si::StepInfo)
    return print(io, "Step $(si.number): $(si.name) ($(round(si.elapsed_s, digits = 2))s)")
end

function Base.show(io::IO, info::AnalysisInfo)
    n = length(info.step_infos)
    return print(io, "AnalysisInfo: $n steps, $(round(info.elapsed_s, digits = 2))s")
end

function Base.show(io::IO, ::MIME"text/plain", info::AnalysisInfo)
    println(io, "AnalysisInfo: $(length(info.step_infos)) steps, $(round(info.elapsed_s, digits = 2))s")
    for s in info.step_infos
        println(io, "  $(s.number). $(s.name) ($(round(s.elapsed_s, digits = 2))s)")
        for (k, v) in s.summary
            println(io, "      $k: $v")
        end
    end
    return
end

# ============================================================
# Multi-Target Types
# ============================================================

"""
    _default_colors(n::Int) -> Vector{Symbol}

Default color palette for multi-target rendering.
2 channels: cyan/magenta. 3 channels: cyan/magenta/yellow.
Supports up to 6 channels; provide explicit colors for more.
"""
function _default_colors(n::Int)
    defaults = [:cyan, :magenta, :yellow, :red, :green, :blue]
    n <= length(defaults) || throw(ArgumentError("Provide explicit colors for >$(length(defaults)) channels"))
    return defaults[1:n]
end

"""
    MultiTargetConfig <: AbstractSMLMConfig

Configuration for multi-target (multi-color) SMLM analysis.

Each channel runs an independent `analyze(data, AnalysisConfig)` pipeline,
then cross-channel steps (composite rendering, alignment) are executed
via dispatch on `AbstractMultiTargetStep` configs.

# Fields
- `labels::Vector{Symbol}`: Channel labels (e.g., `[:actin, :tubulin]`)
- `colors::Vector{Symbol}`: Colors per channel (default: cyan/magenta for 2, CMY for 3)
- `steps::Vector{AbstractMultiTargetStep}`: Ordered multi-target steps (renders, alignment, etc.)
- `outdir::String`: Output directory
- `verbose::Int`: Verbosity level

# Example
```julia
mt = MultiTargetConfig(
    labels = [:actin, :tubulin],
    steps = [
        CompositeRenderConfig(zoom=20.0, strategy=GaussianRender()),
        CrossAlignConfig(),
        CompositeRenderConfig(zoom=20.0, strategy=GaussianRender()),
    ],
    outdir = "output/cell1/",
)
```
"""
@kwdef struct MultiTargetConfig <: SMLMCore.AbstractSMLMConfig
    labels::Vector{Symbol}
    colors::Vector{Symbol} = _default_colors(length(labels))
    steps::Vector{AbstractMultiTargetStep} = AbstractMultiTargetStep[]
    outdir::String
    verbose::Int = Verbosity.STANDARD

    function MultiTargetConfig(labels, colors, steps, outdir, verbose)
        _validate_verbose(verbose)
        new(labels, colors, steps, outdir, verbose)
    end
end

"""
    MultiTargetResult

Result of a multi-target analysis. Holds per-channel `AnalysisResult` objects and
the final SMLD vectors for composite rendering.

# Fields
- `labels::Vector{Symbol}`: Channel labels in order
- `smlds::Vector{SMLMCore.BasicSMLD}`: Per-channel final SMLDs, after the multi-target
  steps (aligned if an alignment step ran)
- `channels::Dict{Symbol, AnalysisResult}`: Per-channel results. `.smld` is the same
  final (aligned) data as `smlds`; `.smld_connected` is the channel's pre-alignment
  connected data and `.drift_model` its drift model
- `step_infos::Vector{StepInfo}`: Multi-target step history
- `outdir::String`: Output directory

# Indexing
```julia
result[:actin]         # Per-channel AnalysisResult (.smld == result.smlds[1])
keys(result)         # Channel labels
result.smlds         # Vector of all SMLDs
```
"""
struct MultiTargetResult
    labels::Vector{Symbol}
    smlds::Vector{SMLMCore.BasicSMLD}
    channels::Dict{Symbol, AnalysisResult}
    step_infos::Vector{StepInfo}
    outdir::String
end

Base.getindex(mtr::MultiTargetResult, key::Symbol) = mtr.channels[key]
Base.keys(mtr::MultiTargetResult) = mtr.labels

"""
    MultiTargetInfo <: AbstractSMLMInfo

Aggregated metadata from a multi-target analysis.

# Fields
- `elapsed_s::Float64`: Total elapsed time in seconds
- `channels::Dict{Symbol, AnalysisInfo}`: Per-channel analysis info
- `step_infos::Vector{StepInfo}`: Multi-target step history (composite renders, alignment, etc.)

Look up a cross-channel step by name with the [`stepinfo`](@ref) / [`stepinfos`](@ref)
accessors (these search `step_infos`, not the per-channel `channels`).
"""
struct MultiTargetInfo <: SMLMCore.AbstractSMLMInfo
    elapsed_s::Float64
    channels::Dict{Symbol, AnalysisInfo}
    step_infos::Vector{StepInfo}
end

"""
    stepinfo(info, name) -> StepInfo

The FIRST pipeline step whose name matches `name` (a `Symbol` or `String`, e.g.
`:frameconnect`), searching `info.step_infos`. Throws `ArgumentError` (listing the
available step names) if none matches. Access the upstream typed info via `.info`,
timing via `.elapsed_s`, config via `.config`.

For `MultiTargetInfo` this searches only the cross-channel `step_infos`, NOT the per-channel
histories in `info.channels`. When a step name repeats (e.g. several `render` steps) this
returns the first; use [`stepinfos`](@ref) to get them all. (This differs from the removed
`steps` Dict, which returned the LAST occurrence.)
"""
function stepinfo(info::Union{AnalysisInfo, MultiTargetInfo}, name::Union{Symbol, AbstractString})
    key = String(name)
    idx = findfirst(si -> si.name == key, info.step_infos)
    idx === nothing && throw(
        ArgumentError(
            "no step named $(repr(key)); available step names: $(join(unique(si.name for si in info.step_infos), ", "))"
        )
    )
    return info.step_infos[idx]
end

"""
    stepinfo(info::AnalysisInfo, T::Type{<:AbstractSMLMConfig}) -> StepInfo

The FIRST pipeline step whose config `isa T`, searching `info.step_infos`. Throws
`ArgumentError` (listing the available step names) if none matches. Useful when the step
name is unknown or ambiguous but the config type is not, e.g. `stepinfo(info, DriftConfig)`.
"""
function stepinfo(info::AnalysisInfo, T::Type{<:SMLMCore.AbstractSMLMConfig})
    idx = findfirst(si -> si.config isa T, info.step_infos)
    idx === nothing && throw(
        ArgumentError(
            "no step with config isa $T; available step names: $(join(unique(si.name for si in info.step_infos), ", "))"
        )
    )
    return info.step_infos[idx]
end

"""
    stepinfos(info, name) -> Vector{StepInfo}

All steps whose name matches `name` (a `Symbol` or `String`), in pipeline order (empty if
none). Use when a step type repeats, e.g. `stepinfos(info, :compositerender)` to recover the
several composite renders that the removed `steps` Dict hid behind suffixed keys. Same
`MultiTargetInfo` caveat as [`stepinfo`](@ref): it searches `step_infos`, not `channels`.
"""
stepinfos(info::Union{AnalysisInfo, MultiTargetInfo}, name::Union{Symbol, AbstractString}) =
    filter(si -> si.name == String(name), info.step_infos)

"""
    stepinfos(info::AnalysisInfo, T::Type{<:AbstractSMLMConfig}) -> Vector{StepInfo}

All steps whose config `isa T`, in pipeline order (empty if none). Mirrors the
type-based [`stepinfo`](@ref).
"""
stepinfos(info::AnalysisInfo, T::Type{<:SMLMCore.AbstractSMLMConfig}) =
    filter(si -> si.config isa T, info.step_infos)

function Base.show(io::IO, mtr::MultiTargetResult)
    n = sum(length(s.emitters) for s in mtr.smlds)
    return print(io, "MultiTargetResult: $(length(mtr.labels)) channels, $n total localizations")
end

function Base.show(io::IO, ::MIME"text/plain", mtr::MultiTargetResult)
    println(io, "MultiTargetResult: $(length(mtr.labels)) channels")
    for (i, label) in enumerate(mtr.labels)
        println(io, "  $label: $(length(mtr.smlds[i].emitters)) localizations")
    end
    return print(io, "Output: $(mtr.outdir)")
end
