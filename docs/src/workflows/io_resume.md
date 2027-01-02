```@meta
CurrentModule = SMLMAnalysis
```

# I/O & Resume

This page covers getting data in and results out: importing raw microscope
acquisitions, saving and reloading localizations, and the per-step checkpoints
that let you iterate on later steps without re-running expensive ones.

## Saving and loading localizations (HDF5)

A finished (or intermediate) `BasicSMLD` is saved to a self-describing HDF5 file
with [`save_smld`](@ref) and read back with [`load_smld`](@ref):

```julia
save_smld("results.h5", result.smld;
          source_file = "/data/experiment.h5",   # recorded in /provenance
          drift_model = result.drift_model)       # optional, embedded in the file
smld = load_smld("results.h5")
```

The file stores emitter columns (positions and uncertainties **in microns**,
photons, background, frame/dataset/track ids), the camera and its calibration,
and optional provenance. `save_smld` also takes `compression` (HDF5 deflate
level 0–9, default `3`). `load_smld` reconstructs the correct emitter type
automatically, including the GaussMLE σ-fitting types (`Emitter2DFitSigma`,
`Emitter2DFitSigmaXY`) and 3D (`Emitter3DFit`), and GaussMLE's fits of two views with the background of both.

To inspect a file without loading all emitters, use [`smld_info`](@ref), which
prints the format version, emitter type, counts, PSF model, save timestamp, and
available emitter fields:

```julia
smld_info("results.h5")
```

## Step checkpoints during a run

When `AnalysisConfig.outdir` is set, the pipeline can drop each step's output
`BasicSMLD` as an HDF5 file (`smld_*.h5`) inside that step's subdirectory, so you can resume from
any step or sweep a later step's parameters without re-running the upstream work.
What gets written is controlled by the `checkpoint` level (see
[Running a Pipeline](@ref) for the level semantics and how to set it):

| Level | Constant | Writes |
|-------|----------|--------|
| 0 | `Checkpoint.NONE` | nothing |
| 1 | `Checkpoint.END` | only the final SMLD-producing step |
| 2 | `Checkpoint.EXPENSIVE` (default) | DetectFit, FrameConnect, Drift, BaGoL |
| 3 | `Checkpoint.ALL` | every SMLD-producing step (filters included) |

Each step uses a stable filename, so you always know where to look:

| Step | Checkpoint file | Written at |
|------|-----------------|------------|
| Detection & Fitting | `smld_raw.h5` | `EXPENSIVE` |
| Frame Connection | `smld_combined.h5` | `EXPENSIVE` |
| Drift Correction | `smld_corrected.h5` (drift model coefficients in `metadata["drift_correction"]`) | `EXPENSIVE` |
| BaGoL | `smld_bagol.h5` | `EXPENSIVE` |
| Filter | `smld_filtered.h5` | `ALL` |
| Intensity Filter | `smld_intensity.h5` | `ALL` |
| Density Filter | `smld_density.h5` | `ALL` |
| Clustering | `smld_clustered.h5` | `ALL` |
| Edge Classification | `smld_edgeclassified.h5` (cell-mask geometry in metadata) | `ALL` |
| A user-defined step that saves nothing itself | `smld.h5`, written by the pipeline | `END`, when it is the last step that writes |

Checkpoints are versioned HDF5 files written by `save_smld`, so reload one with
`load_smld` and pick up the pipeline from there:

```julia
smld = load_smld("output/01_detectfit/smld_raw.h5")   # full BasicSMLD
(smld, _) = analyze(smld, FilterConfig(psf_sigma = :single, precision = (0.0, 0.05)))
```

The default `EXPENSIVE` level guarantees no costly step ever runs producing only
figures — its SMLD is always on disk for downstream iteration.

## Importing microscope data

### File layout: which files are converted

All loaders return images as `[y, x]` then frame, `(ny, nx, frames)`, and camera maps as
`(ny, nx)` (lab image layout, decision 0040; see
[Image layout](@ref "Image layout") in the data model and SMLMDocs `pixels.md`,
<https://JuliaSMLM.github.io/SMLMDocs.jl/dev/pixels/>). How a file stores its array
is decided per dataset, in this order:

- `dimension_order` attribute `"y,x,frame"`, `"y,x"`, `"y,x,z"`, `"HWN"` or `"HW"`:
  loaded as stored.
- `dimension_order` `"x,y,frame"`, `"x,y"` or `"x,y,z"`: converted once at load.
- any other `dimension_order`: `ArgumentError` naming the value.
- no attribute, SMART `Main/data`: legacy `[x, y]` (SMART files written before
  2026-01-29), converted once.
- no attribute, MIC, `Metadata` attribute `Writer` starting `"MicroscopeSeqSR"`:
  `[y, x]`, loaded as stored.
- no attribute, MIC, no `Writer` or a `Writer` not starting so (MATLAB
  `MIC_SEQ_SRcollect`): legacy `[x, y]`, converted once.
- calibration maps: their own `dimension_order`, else the layout resolved for the file's
  data; a map that is not `(ny, nx)` of the data throws `ArgumentError`.

MIC calibration maps use their own `dimension_order` if present, otherwise the rule for the
file's data. Legacy data and maps are converted together at load, so a camera built with
`build_camera_from_mic_h5` lines up pixel for pixel with the images; nothing after the
reader transposes. `Version = "SEQv2"` cannot tell the two MIC writers apart, so `Writer` is
used. Relative to 0.1.1, legacy MIC data now load transposed (localizations from those files
swap x and y). In 0.1.1 `smart_h5_to_array` and file-based detectfit transposed every
SMART file unconditionally, so `[y, x]`-tagged files came out transposed; they now load
as stored.

### SMART microscope H5

The SMART format keeps the image stack under `/Main/data`. Load the full stack
(or a frame range), peek at metadata only, or load the array together with its info:

```julia
images = load_smart_h5("acquisition.h5")                 # (ny, nx, frames), [y, x]
images = load_smart_h5("acquisition.h5"; frame_range = 1:1000)
info   = load_smart_h5_info("acquisition.h5")            # width (nx), height (ny), nframes
data, info = smart_h5_to_array("acquisition.h5"; max_frames = 1000)  # same layout + info
```

### MIC H5

The MIC (MATLAB Instrument Control) format stores one or more data **blocks**,
each treated as a dataset, plus optional per-pixel sCMOS calibration. Pixel size
and QE are not stored and must be supplied when building a camera:

```julia
images, dataset_indices = load_mic_h5("experiment.h5")   # (ny×nx×frames), block per frame
info  = load_mic_h5_info("experiment.h5")                # n_frames, n_blocks, frames_per_block, has_calibration
block = load_mic_h5_block("experiment.h5", 1)            # one block, memory-efficient
cam   = build_camera_from_mic_h5("experiment.h5"; pixel_size = 0.1, qe = 0.9)  # SCMOSCamera from calibration
```

### Loading directly in `DetectFitConfig`

For large acquisitions you usually do not load images into memory yourself.
[`DetectFitConfig`](@ref) reads files directly via `path` (one file) or `paths`
(one file per dataset), with `h5_format = :auto` (default), `:smart`, or `:mic`;
MIC blocks are auto-detected as datasets. A pipeline takes its camera from
`AnalysisConfig`; build one from the file's calibration with
`build_camera_from_mic_h5(path; pixel_size, qe)`. Detection warns when the gain map of a
file does not fit its images; `DetectFitConfig(gain = :uniform)` then does without it
(see [A gain map that does not fit](@ref)).

```julia
cam = build_camera_from_mic_h5("experiment.h5"; pixel_size = 0.1, qe = 0.9)
config = AnalysisConfig(
    camera = cam,
    steps  = [DetectFitConfig(path = "experiment.h5", h5_format = :mic,
                              boxer = BoxerConfig(boxsize = 7, psf_sigma = 0.135, min_photons = 200)), RenderConfig(zoom = 20)],
)
(result, info) = analyze(config)   # no in-memory data argument needed
```

## Output directory layout

With `outdir` set, every step writes a numbered subdirectory —
`outdir/01_detectfit/`, `outdir/02_filter/`, `outdir/05_driftcorrect/`, … — each
containing `config.toml` (the exact config used), `info.toml` (scalar fields of
the step's info struct), a human-readable summary (`stats.md`; BaGoL and edge
classification write their own reports, clustering none), any
verbosity-gated figures, and the checkpoint SMLD described above. A top-level
`outdir/config.toml` records the camera, ROI, verbosity, checkpoint level, and the
full ordered step list. See [Data Model & Provenance](@ref) for what each holds.
