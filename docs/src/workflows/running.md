```@meta
CurrentModule = SMLMAnalysis
```

# Running a Pipeline

This page is a practical guide to running an analysis: the two ways to drive the
pipeline, the `analyze()` entry forms, how to read what comes back, and the two
dials — verbosity and checkpointing — that control how much is written to disk.
For the *why* behind the design, see [The Pipeline Model](@ref); for the catalog
of available steps, see [Pipeline Steps](@ref "Pipeline Steps: Overview").

## Two ways to drive the pipeline

`analyze()` is the only verb. You run a whole pipeline at once (config-driven) or
one step at a time (step-by-step); both call the same dispatch, so a step behaves
identically either way.

### Config-driven (run it all at once)

Build an [`AnalysisConfig`](@ref) holding the camera, an ordered `steps` vector,
and output settings, then hand it to `analyze()`:

```julia
config = AnalysisConfig(
    camera = cam,
    steps = [
        DetectFitConfig(boxer = BoxerConfig(boxsize = 7, psf_sigma = 0.130, min_photons = 200),
                        fitter = GaussMLEConfig(psf_model = GaussianXYNBS())),
        FilterConfig(psf_sigma = :single, precision = (0.0, 0.05)),
        FrameConnectConfig(max_frame_gap = 5),
        DriftConfig(degree = 3, dataset_mode = :continuous, chunk_frames = 2500),
        RenderConfig(zoom = 20, colormap = :inferno),
    ],
    outdir = "output/",
)
(result, info) = analyze(image_stacks, config)
```

This is the form to reach for when the recipe is settled — it captures the entire
pipeline in one provenance-tracked object.

### Step-by-step (inspect between steps)

Call `analyze()` repeatedly, threading the working `smld` from one call into the
next. Each call returns `(smld, step_info::StepInfo)`, so you can inspect counts,
timing, and intermediate figures before deciding the next step's parameters. The
first call takes the image data and a [`DetectFitConfig`](@ref) (which carries its
own `camera`, since there is no `AnalysisConfig` to inject one); every later call
takes the `smld`:

```julia
(smld, info) = analyze(image_stacks,
    DetectFitConfig(camera = cam, boxer = BoxerConfig(boxsize = 7, psf_sigma = 0.135, min_photons = 200)))
@show length(smld.emitters)             # decide the photon cut from this

(smld, info) = analyze(smld, FilterConfig(psf_sigma = :single, precision = (0.0, 0.05)))
(smld, info) = analyze(smld, FrameConnectConfig(max_frame_gap = 5))
(smld, info) = analyze(smld, DriftConfig(degree = 3, dataset_mode = :continuous, chunk_frames = 2500))
(smld, info) = analyze(smld, RenderConfig(zoom = 20); outdir = "output/")   # writes the image
```

Because detection/fitting is the expensive step, a common pattern is to run it
once, save the `smld` (see [I/O & Resume](@ref)), then iterate cheaply on filter
and render parameters.

## `analyze()` entry forms

| Call | Use when |
|------|----------|
| `analyze(data, config::AnalysisConfig)` | The primary form; `data` is one image stack or a `Vector` of stacks (one per dataset). |
| `analyze(data, step1, step2, …; camera, outdir, …)` | Varargs convenience — builds the `AnalysisConfig` for you from positional step configs plus keywords. |
| `analyze(config::AnalysisConfig)` | File-based: no `data` argument. The `DetectFitConfig` carries `path=`/`paths=` and images are loaded from disk. |

The varargs form is handy for short, throwaway runs:

```julia
(result, info) = analyze(image_stacks,
    DetectFitConfig(boxer = BoxerConfig(boxsize = 7, psf_sigma = 0.135, min_photons = 200)),
    FilterConfig(psf_sigma = :single, precision = (0.0, 0.05)),
    FrameConnectConfig(max_frame_gap = 5),
    DriftConfig(degree = 3, dataset_mode = :continuous, chunk_frames = 2500);
    camera = cam, outdir = "output/")
```

The file-based form keeps large acquisitions off the heap — the data argument is
omitted entirely:

```julia
config = AnalysisConfig(
    camera = cam,
    steps = [DetectFitConfig(path = "data.h5", h5_format = :mic,
                             boxer = BoxerConfig(boxsize = 7, psf_sigma = 0.135, min_photons = 200)),
             FilterConfig(psf_sigma = :single, precision = (0.0, 0.05)),
             RenderConfig(zoom = 20)],
    outdir = "output/",
)
(result, info) = analyze(config)
```

## Reading the result

A full pipeline run returns an [`AnalysisResult`](@ref) and an [`AnalysisInfo`](@ref):

```julia
result.smld             # final BasicSMLD after all steps
result.smld_connected   # tracks from FrameConnectConfig (nothing if not run)
result.drift_model      # fitted drift polynomial from DriftConfig (nothing if not run)

info.elapsed_s          # total wall time, seconds
stepinfo(info, :driftcorrect).info  # upstream info struct, looked up by step name
info.step_infos         # Vector{StepInfo}: per-step timing, config, summary
```

The emitters in `result.smld` carry positions and uncertainties **in microns**;
see [Data Model & Provenance](@ref) for the full type layout and what each step
contributes to the `(result, info)` tuple. In the step-by-step style the second
tuple element of each call is a single `StepInfo` rather than the aggregated
`AnalysisInfo`.

## Output directory

Setting `outdir` turns on disk output. Each step writes into its own numbered
subdirectory, `outdir/NN_stepname/`, alongside a top-level `config.toml` (the full
`AnalysisConfig`) and `summary.md` (the run timing/result table):

```
output/
├── config.toml          # AnalysisConfig: camera, ROI, verbosity, step manifest
├── summary.md           # per-step timing and result table
├── log.txt              # teed @info output
├── 01_detectfit/        # config.toml, info.toml, stats.md, figures
├── 02_filter/
├── 04_driftcorrect/
└── 08_render/
```

Each step subdir holds `config.toml` (that step's config), `info.toml` (scalar
fields of the step's info struct), a readable summary (`stats.md` for most steps), and
any figures gated by the verbosity level. With `outdir = nothing` (the default) nothing is written and the
pipeline runs in-memory only. For saving and reloading the `smld` itself across
sessions, see [I/O & Resume](@ref).

**Give each run a folder of its own.** A run writes over the files of an earlier one, but does not delete those it has no new version of: with a lower `checkpoint` or `verbose`, or with
fewer steps, the localizations or figures of the earlier run stay beside the new reports. A pipeline warns about the files in its step folders that it did not write, and lists them in
`summary.md`; a run for several channels warns. Steps called one by one with `outdir` do not.

## Verbosity levels

The `verbose` field (default `Verbosity.STANDARD`) controls how much diagnostic
output each step produces. Levels are cumulative — each adds to the ones below it:

| Level | Constant | Adds |
|-------|----------|------|
| 0 | `Verbosity.SILENT` | Errors only |
| 1 | `Verbosity.PROGRESS` | Step names, counts, timing |
| 2 | `Verbosity.STANDARD` | + `stats.md` and the figures (fit quality, overlays, localizations per frame, drift plots) |
| 3 | `Verbosity.DETAILED` | + tables: `detailed_stats.md` (filter, per criterion) and `per_dataset.md` (drift) |
| 4 | `Verbosity.DEBUG` | + MP4 movies of the detection sample frames |

```julia
config = AnalysisConfig(camera = cam, steps = [...], verbose = Verbosity.DETAILED)

# or per call, step-by-step
(smld, info) = analyze(smld, FilterConfig(psf_sigma = :single, precision = (0.0, 0.05)); outdir = "output/", verbose = Verbosity.DETAILED)
```

## Checkpoint levels

The `checkpoint` field (default `Checkpoint.EXPENSIVE`) controls which steps
persist their output `smld` to disk as an HDF5 checkpoint (`load_smld`), so you can resume
downstream work without re-running upstream steps:

| Level | Constant | Writes |
|-------|----------|--------|
| 0 | `Checkpoint.NONE` | No SMLD checkpoints |
| 1 | `Checkpoint.END` | Only the final SMLD-producing step's output |
| 2 | `Checkpoint.EXPENSIVE` | Expensive steps (DetectFit, FrameConnect, Drift, BaGoL); cheap filters skipped *(default)* |
| 3 | `Checkpoint.ALL` | Every SMLD-producing step |

The `EXPENSIVE` default guarantees that no costly step ever runs leaving only
image/diagnostic output — its `smld` is always on disk for the next iteration.
Checkpoints require `outdir` to be set. See [I/O & Resume](@ref) for loading them
back.

Rendering and statistics steps do not move the `END` checkpoint: the last step
that writes an SMLD keeps its own filename and any accompanying drift model. A
custom step counts as a writer (see [Extending the Pipeline](@ref)); if it saves
nothing into `outdir` itself, the pipeline saves its output as `smld.h5` in the
step's directory.

```julia
config = AnalysisConfig(camera = cam, steps = [...], outdir = "output/",
                        checkpoint = Checkpoint.ALL)
```
