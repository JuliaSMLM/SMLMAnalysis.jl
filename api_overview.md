# SMLMAnalysis API Overview

AI-parseable API reference for SMLMAnalysis.jl.

## Design Concepts

**Dispatch-based pipeline**: The pipeline loop calls `analyze(state, config)` for each step. Routing is pure Julia method dispatch on `(state_type, config_type)` -- no step registry, no `isa` checks. Adding a new step requires only a new config type and `analyze()` method; the orchestrator needs no changes.

**Tuple-pattern returns**: Every `analyze()` call returns `(result, info)`. Pipeline-level: `(AnalysisResult, AnalysisInfo)`. Step-level: `(smld_or_image, StepInfo)`.

**Two-layer steps**: Each step has an internal function that does the work (e.g., `filter_step()` → `(filtered, FilterInfo)`) and a thin `analyze()` wrapper that times it and creates a `StepInfo`. The `StepInfo` wraps the typed info with step number, timing, config, and summary dict.

**Composability**: Steps can be reordered, repeated, or omitted freely after `DetectFitConfig`. Wrong ordering gives an `ArgumentError` naming the step and its input.

**Config provenance**: Some configs are defined locally (`DetectFitConfig`, `FilterConfig`), others are re-exported from upstream packages via const aliases (`DriftConfig = SMLMDriftCorrection.DriftConfig`).

## Non-exported but public

Only names a user must *type* to build/run a pipeline are exported (see the module
docstring). Result/info structs are received via dot-access, not typed, so they are
not exported; when a type annotation is still needed, reach them as `SMLMAnalysis.Name`:
`AnalysisResult`, `AnalysisInfo`, `StepInfo`, `AbstractSMLMConfig`, `AbstractSMLMInfo`,
`AbstractMultiTargetStep`, `MultiTargetResult`, `MultiTargetInfo`, `DetectFitInfo`,
`FilterInfo`, `DensityFilterInfo`, `IntensityFilterInfo`, `BaGoLInfo`,
`CompositeRenderInfo`, `CrossAlignInfo`, `CrossCorrInfo`. The `step_name`/`step_outdir`
extension hooks (for [Extending the Pipeline](https://JuliaSMLM.github.io/SMLMAnalysis.jl/dev/workflows/extending/))
are reached the same way.

Upstream re-exports were trimmed to the same rule: `AbstractCamera`, `BasicSMLD`,
`Emitter2DFit`/`Emitter3DFit`, `ROIBatch` (`SMLMCore`); `detect_h5_format` (`SMLMio`);
`StaticSMLMConfig`,
`simulate`/`gen_images`, `Nmer2D`/`Line2D`/`GenericFluor` (`SMLMSim`); `fit` (`GaussMLE`);
`frameconnect`, `CalibrationResult` (`SMLMFrameConnection`); `driftcorrect`, `align_smld`,
`AlignInfo` (`SMLMDriftCorrection`); `run_bagol`, `BaGoLDiagnostics` (`SMLMBaGoL`);
`render` (`SMLMRender`); `cluster`/`cluster_statistics`, `AbstractClusterConfig`,
`AbstractStatisticsConfig`, `ClusterInfo`, `ClusterStatisticsInfo`,
`in_cell`/`interior_mask`/`interior_fraction`, `AbstractEdgeClassifyConfig`,
`EdgeClassifyInfo`, `CellPolygon`, `MultiCellMask` (`SMLMClustering`) all still work,
qualified with their owning package.

## Core Functions

### analyze

```julia
(result, info) = analyze(data, config::AnalysisConfig) -> (SMLMAnalysis.AnalysisResult, SMLMAnalysis.AnalysisInfo)
(result, info) = analyze(config::AnalysisConfig) -> (SMLMAnalysis.AnalysisResult, SMLMAnalysis.AnalysisInfo)  # file-based
(result, info) = analyze(data, steps...; camera, kwargs...) -> (SMLMAnalysis.AnalysisResult, SMLMAnalysis.AnalysisInfo)  # varargs
```

Run complete SMLM analysis pipeline. Returns tuple of (AnalysisResult, AnalysisInfo).

**Arguments:**
- `data`: Image data - `Vector{AbstractArray{<:Real,3}}` (multi-dataset) or `AbstractArray{<:Real,3}` (single dataset)
- `config`: `AnalysisConfig` with camera, steps, and output settings

For file-based workflows (MIC/SMART H5), use `analyze(config)` with `DetectFitConfig(path=...)`.

### Step Dispatch

Individual steps use `analyze()` with typed configs:

```julia
(smld, info)  = analyze(data, cfg::DetectFitConfig; outdir, step_number, verbose)
(smld, info)  = analyze(cfg::DetectFitConfig; ...)  # file-based (requires camera in config)
(smld, info)  = analyze(smld, cfg::FilterConfig; outdir, step_number, verbose)
(smld, info)  = analyze(smld, cfg::FrameConnectConfig; outdir, step_number, verbose)
(smld, info)  = analyze(smld, cfg::DriftConfig; outdir, step_number, verbose)
(smld, info)  = analyze(smld, cfg::DensityFilterConfig; outdir, step_number, verbose)
(smld, info)  = analyze(smld, cfg::IntensityFilterConfig; outdir, step_number, verbose)
(smld, info)  = analyze(smld, cfg::BaGoLConfig; outdir, step_number, verbose)
(smld, info)  = analyze(smld, cfg::RenderConfig; outdir, step_number, verbose)  # image written to outdir; smld passes through
```

Calibration is not a standalone step: set `FrameConnectConfig(calibration=CalibrationConfig(...))`
and it runs inside frame connection. Clustering, edge classification, and the
multi-target steps (`CompositeRenderConfig`, `CrossAlignConfig`, `CrossCorrConfig`)
dispatch on their own config types — see [Step Configs](#step-configs) below.

Each returns `(result, StepInfo)` where StepInfo wraps:
- Timing (`elapsed_s`), config, step number, summary dict
- Typed `info` field (e.g., `FilterInfo`, `DriftInfo`, `FrameConnectInfo`)

## Types

### AnalysisResult

Immutable result from `analyze()`.

**Fields:**
- `smld::SMLMCore.BasicSMLD` - Final localizations
- `smld_connected::Union{SMLMCore.BasicSMLD, Nothing}` - Connected localizations (if frameconnect was run)
- `drift_model` - Drift correction model (if driftcorrect was run)

### AnalysisConfig

Complete pipeline description.

**Fields:**
- `camera::SMLMCore.AbstractCamera` - Camera model (required)
- `steps::Vector{SMLMAnalysis.AbstractSMLMConfig}` - Ordered pipeline steps
- `roi::Union{NamedTuple, Nothing}` - Optional ROI as `(x=100:300, y=50:200)`
- `outdir::Union{String, Nothing}` - Output directory
- `verbose::Int` - Verbosity level (default: `Verbosity.STANDARD`)
- `checkpoint::Int` - Which steps persist their output SMLD as HDF5 `smld_*.h5` (default: `Checkpoint.EXPENSIVE`; see Checkpoint Levels)

### AnalysisInfo

Aggregated metadata from pipeline run.

**Fields:**
- `elapsed_s::Float64` - Total elapsed time in seconds
- `step_infos::Vector{SMLMAnalysis.StepInfo}` - Full step history

Look up a step by name with `stepinfo(info, name)` (first match, throws `ArgumentError`
listing available step names if none) or `stepinfos(info, name)` (all matches, in order).
Both also accept a config type in place of `name` (e.g. `stepinfo(info, DriftConfig)`).
`name` is a `Symbol` or `String`; both return `StepInfo`; reach the upstream typed info
via `.info`.

**Step info types** (via `stepinfo(info, name).info`):
- `:detectfit` -> `DetectFitInfo` (its `boxes_info::Vector{BoxesInfo}` / `fit_info::Vector{GaussMLEFitInfo}` hold the per-dataset upstream infos)
- `:filter` -> `FilterInfo`
- `:intensityfilter` -> `IntensityFilterInfo`
- `:frameconnect` -> `FrameConnectInfo` (calibration result, if any, on `.calibration`)
- `:driftcorrect` -> `DriftInfo`
- `:densityfilter` -> `DensityFilterInfo`
- `:bagol` -> `BaGoLInfo`
- `:render` -> `RenderInfo` (one `StepInfo` per render step; use `stepinfos` for repeats)

### StepInfo <: AbstractSMLMInfo

Logged after each step execution.

**Fields:**
- `number::Int` - Step number in the pipeline
- `name::String` - Step name (derived from config type, e.g., `"filter"`)
- `config::SMLMAnalysis.AbstractSMLMConfig` - Configuration used
- `timestamp::DateTime` - When the step completed
- `elapsed_s::Float64` - Duration in seconds
- `summary::Dict{Symbol, Any}` - Step statistics (counts, rates, etc.)
- `info::Union{SMLMAnalysis.AbstractSMLMInfo, Nothing}` - Typed upstream info struct (FilterInfo, DriftInfo, etc.)

**Constructor:**
```julia
SMLMAnalysis.StepInfo(number, cfg, elapsed_s, summary_dict; info=typed_info)
```

### MultiTargetConfig

Configuration for multi-channel analysis.

**Fields:**
- `labels::Vector{Symbol}` - Channel labels (e.g., `[:actin, :tubulin]`)
- `colors::Vector{Symbol}` - Colors per channel (default: cyan/magenta for 2, CMY for 3)
- `steps::Vector{SMLMAnalysis.AbstractMultiTargetStep}` - Multi-target steps run after the
  per-channel pipelines (`CompositeRenderConfig`, `CrossAlignConfig`, `CrossCorrConfig`)
- `outdir::String` - Output directory (required)
- `verbose::Int` - Verbosity level (default: `Verbosity.STANDARD`)

### MultiTargetResult

Result of multi-channel analysis. Access per-channel results via `result[:label]`
(`keys(result)` lists the labels in order).

**Fields:**
- `labels::Vector{Symbol}` - Channel labels
- `smlds::Vector{SMLMCore.BasicSMLD}` - Per-channel SMLDs (aligned if a `CrossAlignConfig` ran)
- `channels::Dict{Symbol, SMLMAnalysis.AnalysisResult}` - Per-channel results; `.smld` is the same final (aligned) data as `smlds`, `.smld_connected` the channel's pre-alignment connected data
- `step_infos::Vector{SMLMAnalysis.StepInfo}` - The cross-channel steps' infos
- `outdir::String` - Root output directory

`SMLMAnalysis.MultiTargetInfo` (the second return) has `elapsed_s`, `channels::Dict{Symbol,SMLMAnalysis.AnalysisInfo}`,
and `step_infos::Vector{SMLMAnalysis.StepInfo}`; `stepinfo(info, :crossalign)` searches `step_infos`.

## Step Configs

### DetectFitConfig

Combined detection + fitting step. Embeds native upstream configs (`BoxerConfig` from SMLMBoxer, `GaussMLEConfig` from GaussMLE).

```julia
DetectFitConfig(;
    boxer=BoxerConfig(boxsize=9, psf_sigma=0.135),  # Detection config
    fitter=GaussMLEConfig(psf_model=GaussianXYNBS()),  # Fitting config
    camera=nothing,           # Required for analyze() dispatch; injected by AnalysisConfig pipeline
    path=nothing,             # File-based loading
    paths=nothing,            # Multiple files (one per dataset)
    dataset_frames=nothing,   # Explicit frame ranges splitting one file into datasets
    datasets=nothing,         # Subset of resolved sources to run (e.g. [1, 2, 5]); reindexed 1:n
    h5_format=:auto,          # :auto, :smart, :mic
    pixel_size=nothing,       # µm; direct analyze(cfg) only: with h5_format=:mic and camera=nothing, builds an SCMOSCamera from the file's calibration
    qe=1.0,                   # quantum efficiency for that MIC-built camera
    movie_fps=nothing,        # frame rate used for DEBUG-verbosity frame movies
    psf_file=nothing,         # learned 3D PSF (HDF5 from PSFLearning or MicroscopePSFs) in place of fitter.psf_model
    psf_z_range=nothing,      # (min, max) z to fit, µm; nothing = all the PSF covers
    views=nothing,            # TwoViewConfig: two images of each molecule (polarizations, focal planes), fitted together
)
```

**TwoViewConfig** (with a `psf_file` that holds a two-channel `MultiChannelPSF`; view 1 is its reference channel, and positions come out in its coordinates):

```julia
TwoViewConfig(;
    region1=nothing,          # pixels of view 1 on the camera, e.g. (x = 1:256, y = 1:512); a backward range turns a mirrored view round
    region2=nothing,          # pixels of view 2; needed when both views are on one camera
    origin=:chip,             # positions of the PSF's registration count from the camera's corner; :view = from each region's first pixel
    camera2=nothing,          # camera of view 2, when it has its own; then data = (stacks1, stacks2)
    paths2=nothing,           # files of view 2, one for each of path/paths
    pair_distance=nothing,    # µm; nothing = 2 * psf_sigma, at least 2 pixels
)
```

Results are `GaussMLE.Emitter3DFitJoint`: `z`, `σ_z`, `photons` (both views), `bg` and `bg2`. `stepinfo(info, :detectfit).info.two_views` holds the check of the registration; a warning says when it is wrong.
Do not filter a polarization movie by p-value: the split of the light is fixed in the PSF.

**BoxerConfig** key fields: `boxsize` (Int, default 7), `psf_sigma` (Float64, microns), `min_photons` (Float64, default 500: photons of a noise-free spot centered on a pixel that is just detected. Too high for most movies: set the value that the step's `stats.md` gives, 5 times the noise), `overlap` (Float64), `backend` (Symbol), `sigma_small`/`sigma_large` (advanced).

**GaussMLEConfig** key fields: `psf_model` (PSFModel), `iterations` (Int), `backend` (Symbol), `constraints` (ParameterConstraints), `batch_size` (Int).

Dataset boundaries are inferred from data structure (not a user integer):
- `Vector{Array}` data -> N datasets
- `path` with `:mic` format -> blocks auto-detected as datasets
- `paths` -> one file per dataset

### FilterConfig

Filter localizations by quality metrics.

Every criterion is a `(min, max)` tuple and **defaults to `nothing` (disabled)**; an
empty `FilterConfig()` passes everything through.

```julia
FilterConfig(;
    photons=nothing,          # (min, max) photon range, e.g. (500.0, Inf)
    precision=nothing,        # (min, max) lateral precision max(σ_x, σ_y), µm, e.g. (0.0, 0.05), which drops failed fits
    pvalue=nothing,           # (min, max) goodness-of-fit p-value range, e.g. (1e-3, 1.0)
    psf_sigma=nothing,        # (min, max) PSF sigma range (µm), :auto for mode ± 10 %, or :single
                              #   (up to a single molecule's width: drops two molecules fitted as one);
                              #   a number gives that width (µm) in place of measuring it
    z=nothing,                # (min, max) axial position, µm (3D only; no-op on 2D)
    sigma_z=nothing,          # (min, max) axial precision, µm (3D only; no-op on 2D)
)
```

### FrameConnectConfig (from SMLMFrameConnection)

Link localizations across frames.

```julia
FrameConnectConfig(;
    max_frame_gap=5,
    max_sigma_dist=5.0,
    n_density_neighbors=2,
    max_neighbors=2,
)
```

### CalibrationConfig (nested in FrameConnectConfig)

Calibrate localization uncertainties using frame-to-frame scatter. Not a standalone
step: pass it as `FrameConnectConfig(calibration=CalibrationConfig(...))` and it runs
inside frame connection (link → calibrate → combine). Results land in
`FrameConnectInfo.calibration`.

```julia
CalibrationConfig(;
    clamp_k_to_one=true,
    filter_high_chi2=false,       # deprecated, no effect
    chi2_filter_threshold=6.0,    # deprecated, no effect
)
```

### DriftConfig (from SMLMDriftCorrection)

Correct sample drift.

```julia
DriftConfig(;
    degree=2,
    dataset_mode=:registered,     # :registered or :continuous
    n_chunks=0,
    chunk_frames=0,
    maxn=100,
    quality=:singlepass,          # :singlepass, :iterative, or :fft
    auto_roi=false,
    max_iterations=10,
    convergence_tol=0.001,
)
```

### DensityFilterConfig

Filter by local neighbor density.

```julia
DensityFilterConfig(;
    n_sigma=2.0,              # Neighbor search radius (sigma units)
    min_neighbors=:auto,      # :auto finds it from the neighbors that random places in the field have
)
```

### RenderConfig (from SMLMRender)

Generate super-resolution images. Uses SMLMRender.RenderConfig directly.

```julia
RenderConfig(;
    strategy=GaussianRender(),  # GaussianRender(), HistogramRender(), CircleRender(), EllipseRender()
    zoom=nothing,               # Zoom factor for camera FOV mode
    pixel_size=nothing,         # Pixel size in nm (data bounds mode)
    colormap=nothing,           # :inferno, :viridis, :turbo, etc.
    color_by=nothing,           # nil=density, or :absolute_frame, :photons, :z
    clip_percentile=0.99,
    filename=nothing,           # Auto-generated if outdir set
)
```

### IntensityFilterConfig

Reject multi-emitter events via a Poisson upper-tail test against a spatially-varying
excitation field.

```julia
IntensityFilterConfig(;
    cutoff=0.01,                # p-value cutoff
    field_mode=:gaussian,       # :uniform or :gaussian (2D beam fit for λ(x,y))
    n_bins=10,                  # spatial grid bins per axis for the field estimate
    min_bin_count=30,           # minimum localizations per bin to estimate its rate
    rate_percentile=0.95,       # percentile for single-emitter rate estimation
    estimate_p2=true,           # estimate the double-emitter fraction p₂
    p2_method=:mixture,         # :mixture (two-component fit; no estimate when its model does not describe the counts) or :tail (legacy tail ratio)
    p2_tail_threshold=1.0,      # τ (units of λ) for the :tail method
    p2_n_bins=200,              # histogram bins for the p₂ estimators
)
```

### BaGoLConfig (from SMLMBaGoL)

Bayesian grouping of localizations (RJMCMC). Run after FrameConnect, before Render.
Fields pass directly to `SMLMBaGoL.run_bagol`.

```julia
BaGoLConfig(;
    μ=10.0,                     # expected locs per emitter
    shape=2.0,                  # NegBin shape (1=dSTORM, >1=DNA-PAINT)
    learn_distribution=true,    # true/false/:mu/:shape
    n_iterations=4000, burn_in=2000,
    partition_sigma=3.0,        # DBSCAN threshold in sigma units
    se_adjust=:auto,            # :auto estimates excess uncertainty τ and adds it in quadrature; 0.0 = none; a number = manual τ (µm)
    posterior_pixel_size=0.001, # 1 nm posterior image (0.0 disables)
)
```

Many more fields exist (model choices, split/merge tuning, partitioning); see the
SMLMBaGoL documentation.

### Clustering & spatial statistics (from SMLMClustering)

`analyze(smld, cfg)` where `cfg` is a cluster or statistics config. Config types are
re-exported: `DBSCANConfig`, `HDBSCANConfig`, `HierarchicalConfig`, `VoronoiConfig`
(clustering); `HopkinsConfig`, `VoronoiDensityConfig` (spatial-tendency statistics).

```julia
(smld, info) = analyze(smld, DBSCANConfig(eps_nm=50.0, min_points=5))
```

### Edge classification (from SMLMClustering)

Non-destructive interior/edge labelling of a cell's localizations. Config types
re-exported: `OuterPolygonConfig`, `KdeValleyConfig`. The class is written to
`info.class` / `SMLMClustering.interior_mask`; emitters are not removed.

```julia
(smld, info) = analyze(smld, OuterPolygonConfig())
```

### Multi-target steps

Dispatch on `Vector{SMLMCore.BasicSMLD}` inside a `MultiTargetConfig` pipeline.
Every step's `analyze(smlds, cfg; outdir, step_number, verbose, labels, colors)`
method is called with both `labels` and `colors` keywords, whether or not it
reads either — a custom `AbstractMultiTargetStep`'s `analyze` method must accept
both:

- `CompositeRenderConfig(; strategy, zoom, colors, clip_percentile=:auto, scalebar)` —
  multi-channel composite render (pass-through).
- `CrossAlignConfig(; align=AlignConfig())` — cross-channel alignment; every parameter (incl. `verbose`) lives on the upstream `AlignConfig`
  (state-modifying; returns aligned SMLDs).
- `CrossCorrConfig(; r_max, dr)` — pairwise cross-correlation g(r).

## Info Types

Every info struct in the ecosystem records wall time as **`elapsed_s::Float64`**
(seconds). Field lists below are the live `fieldnames` of the resolved versions; see each
upstream docstring for types and meaning.

### Native to SMLMAnalysis

- `SMLMAnalysis.DetectFitInfo`: `boxes_info`, `fit_info` (per-dataset upstream infos), `n_datasets`, `n_rois`, `n_fits`, `n_frames_per_dataset`, `elapsed_s`, `selected_source_indices`, `n_nonfinite`, `n_out_of_field`, `width_stats` (`set_width`, `usual_width` per dataset, `wide`, `density` at start, middle and end, `n_isolated`, `isolated_low_pvalue`, `problem`)
- `SMLMAnalysis.FilterInfo`: `n_before`, `n_after`, `elapsed_s`
- `SMLMAnalysis.IntensityFilterInfo`: `n_before`, `n_after`, `field_mode`, `lambda_max_global`, `field_params`, `field_fit_r2`, `elapsed_s`, `p2_estimate` (or `nothing`), `p2_tail_threshold`, `p2_tail_obs`, `p2_tail_f2`, `p2_misfit`
- `SMLMAnalysis.DensityFilterInfo`: `n_before`, `n_after`, `threshold`, `elapsed_s`
- `SMLMAnalysis.BaGoLInfo`: `n_locs_in`, `n_emitters`, `compression`, `final_μ`, `final_shape`, `n_partitions`, `tau_um`, `diagnostics` (`SMLMBaGoL.BaGoLDiagnostics`)
- `SMLMAnalysis.CompositeRenderInfo`: `render_info`, `strategy`, `zoom`, `n_channels`, `elapsed_s`
- `SMLMAnalysis.CrossAlignInfo`: `align_info` (upstream `SMLMDriftCorrection.AlignInfo`), `shifts` (per-channel measured `(x, y)` displacement in µm; with `transform=:shift` the step subtracts it), `max_shift_nm`, `elapsed_s`
- `SMLMAnalysis.CrossCorrInfo`: `r`, `g`, `n_a`, `n_b`, `area`, `r_max`, `dr`, `channel_a`, `channel_b`, `elapsed_s`

### BoxesInfo (from SMLMBoxer)

```julia
struct BoxesInfo
    backend::Symbol
    elapsed_s::Float64
    device_id::Int
    n_rois::Int
    batch_size
    n_batches
    memory_per_batch
end
```

### FrameConnectInfo (from SMLMFrameConnection)

```julia
struct FrameConnectInfo{T}
    connected::SMLMCore.BasicSMLD{T}
    n_input::Int
    n_tracks::Int
    n_combined::Int
    n_filtered::Int                     # tracks dropped by FrameConnectConfig.track_length
    elapsed_s::Float64
    algorithm::Symbol
    n_preclusters::Int
    calibration                         # SMLMFrameConnection.CalibrationResult, or nothing when no CalibrationConfig was set
    gap_probabilities::Vector{Float64}  # share of the localizations whose track goes on 1, 2, ... frames later
    uncertainty_scale::Float64          # scatter of linked localizations over what their uncertainties allow, 1 to 3
end
```

`SMLMFrameConnection.CalibrationResult` fields: `sigma_motion_nm`, `k_scale`, `A`, `B`, `A_sigma`, `B_sigma`,
`r_squared`, `mean_chi2`, `n_pairs`, `n_tracks_used`, `n_tracks_filtered`, `bin_centers`,
`bin_observed`, `bin_counts`, `frame_shifts`, `calibration_applied`, `warning`, `A_applied`, `B_applied`
(`A` and `B` after any clamp; `A_applied` is in µm², and `sigma_motion_nm` is `1000 * sqrt(A_applied/2)`).

### DriftInfo (from SMLMDriftCorrection)

```julia
struct DriftInfo
    model::AbstractIntraInter
    elapsed_s::Float64
    backend::Symbol
    iterations::Int
    converged::Bool
    entropy::Float64
    history::Vector{Float64}
    roi_indices
    residual_correlation    # linear trend only; not a measure of how good the correction is
    dataset_mode::Symbol
    chunk_frames::Int
    n_chunks::Int
end
```

### RenderInfo (from SMLMRender)

```julia
struct RenderInfo
    elapsed_s::Float64
    backend::Symbol
    device_id::Int
    n_emitters_rendered::Int
    output_size::Tuple{Int,Int}
    pixel_size_nm::Float64
    strategy::Symbol
    color_mode::Symbol
    field_range::Union{Nothing, Tuple{Float64,Float64}}
    scalebar_length_um
end
```

### SimInfo (from SMLMSim)

```julia
struct SimInfo
    elapsed_s::Float64
    backend::Symbol
    device_id::Int
    seed::Union{UInt64, Nothing}
    smld_true::Union{SMLD, Nothing}
    smld_model::Union{SMLD, Nothing}
    n_patterns::Int
    n_emitters::Int
    n_localizations::Int
    n_frames::Int
end
```

### ImageInfo (from SMLMSim)

```julia
struct ImageInfo
    elapsed_s::Float64
    backend::Symbol
    device_id::Int
    frames_generated::Int
    n_photons_total::Float64
    output_size::Tuple{Int,Int,Int}
end
```

## Verbosity Levels

```julia
module Verbosity
    const SILENT = 0    # Errors only
    const PROGRESS = 1  # Step names + counts
    const STANDARD = 2  # + stats.md, basic figures
    const DETAILED = 3  # + per-criterion filter and per-dataset drift tables
    const DEBUG = 4     # + MP4, frame-by-frame
end
```

## I/O Functions

### save_smld / load_smld

```julia
save_smld(path::String, smld::SMLMCore.BasicSMLD)
smld = load_smld(path::String) -> SMLMCore.BasicSMLD
```

HDF5 serialization of SMLD data. (`save_smld` also takes
`source_file`, `drift_model`, and `compression` keywords.)

### H5 Loading

The MIC and SMART readers are SMLMio's own functions, re-exported unchanged;
`SMLMAnalysis.detect_h5_format(path)` (SMLMio's, not exported) returns `:mic` or `:smart`.

Every loader returns images as `[y, x]` then frame (`(ny, nx, frames)`) and camera maps as
`(ny, nx)` (lab image layout, decision 0040; SMLMDocs `pixels.md`). The stored layout is the
dataset's `dimension_order` attribute (`"y,x,frame"`, `"y,x"`, `"y,x,z"`, `"HWN"`, `"HW"` as
stored; `"x,y,frame"`, `"x,y"`, `"x,y,z"` converted; any other value throws
`ArgumentError`). Without it: untagged SMART (`Main/data`) is legacy `[x, y]`; untagged
MIC is `[y, x]` when `Metadata`'s `Writer` attribute starts with `"MicroscopeSeqSR"`,
otherwise (no `Writer`, or another one) legacy MATLAB `[x, y]`. An untagged calibration
map takes the layout resolved for the file's data (its own tag wins); a map that is not
`(ny, nx)` of the data throws `ArgumentError`. Legacy data and calibration maps are
converted together, once, at load.

```julia
# SMART microscope format (/Main/data)
# ONE array (ny, nx, frames), not a tuple
images = load_smart_h5(path; frame_range=nothing)
info   = load_smart_h5_info(path)                     # width, height, nframes, dtype, file_size_gb
# the pair-returning form: (data, info)
data, info = smart_h5_to_array(path; max_frames)

# MIC (MATLAB Instrument Control) format — one or more blocks, each a dataset
# images (ny, nx, frames) + block index per frame
images, dataset_indices = load_mic_h5(path; max_frames, max_blocks)
info  = load_mic_h5_info(path)                                        # n_frames, n_blocks, frames_per_block, has_calibration
block = load_mic_h5_block(path, block_index)
# raw (offset, variance, gain), each (ny, nx)
cal   = load_mic_h5_calibration(path)
cal2  = load_mic_h5_calibration_for_scmos(path)                       # (offset, readnoise, gain) in SCMOSCamera's convention
cam   = build_camera_from_mic_h5(path; pixel_size, qe=1.0)            # SCMOSCamera from the file's calibration
```

`load_smart_h5` returns a single array: writing `data, info = load_smart_h5(path)` does
**not** error — it iterates the 3-D stack and binds two pixel values. Use
`smart_h5_to_array` for the `(data, info)` pair.

## AI Assistant Guide

### install_agent_guide

```julia
install_agent_guide(; tool=:claude, scope=:project, track=false,
                      overwrite=false, dir=pwd()) -> String
```

Writes a hierarchical, version-stamped ecosystem guide (the `analyze()` pipeline plus
every sub-package's `api_overview.md`, read from each `pkgdir`) for an AI coding
assistant. Returns the installed skill/bundle directory. Follows the lab
skills-installer convention (namespaced dir, `x-` provenance stamp, own-install
idempotent refresh).

- `tool`: `:claude` → Claude Code skill (`.claude/skills/smlma-ecosystem/SKILL.md` + `reference/*.md`); `:codex` → `smlm-agent-guide/` bundle + a managed block in `AGENTS.md`.
- `scope`: `:project` (into `dir`) or `:user` (into `~/.claude` / `~/.codex`).
- `track`: project scope only — when `false` (default) the guide is added to `.gitignore`; with `track=true` it is not, so you can commit it.
- `overwrite`: replace a target **not** installed by this installer (hand-made, or another package's). Re-running refreshes our own stamped install without it.

### uninstall_agent_guide / agent_guide_status

```julia
uninstall_agent_guide(; tool=:claude, scope=:project, dir=pwd()) -> Vector{String}
agent_guide_status(; tool=:claude, scope=:project, dir=pwd()) -> NamedTuple
```

`uninstall_agent_guide` removes a previously installed guide, but only targets carrying
this installer's provenance stamp (a hand-made skill or another package's install is
left untouched); returns the paths removed. `agent_guide_status` is a doctor: returns
`(; installed, path, source_version, source_commit, current_version, stale)`, with
`stale=true` when the installed version differs from the resolved one.
