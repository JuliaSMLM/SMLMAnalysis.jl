```@meta
CurrentModule = SMLMAnalysis
```

# Detection & Fitting

This is the first step of every pipeline: it turns raw camera frames into
localizations. It detects candidate molecules and cuts a small region of interest
(ROI) around each ([SMLMBoxer](https://github.com/JuliaSMLM/SMLMBoxer.jl)), then
fits a point-spread-function model to every ROI to recover a sub-pixel position,
photon count, background, and per-localization uncertainty
([GaussMLE](https://github.com/JuliaSMLM/GaussMLE.jl)). It is selected by a
`DetectFitConfig`.

```julia
analyze(images, DetectFitConfig(camera = cam,
                                boxer = BoxerConfig(boxsize = 9, psf_sigma = 0.130),
                                fitter = GaussMLEConfig(psf_model = GaussianXYNBS())))
# → (smld, StepInfo)
```

## When to use / prerequisites

- **Always first.** Detection & fitting is the only step that produces a
  `BasicSMLD` from raw image data; every other step consumes and returns an
  existing `smld`. Placing another step before it is an `ArgumentError` (see
  [The Pipeline Model](@ref)).
- Needs a **camera**. In a full pipeline the camera is injected automatically
  from `AnalysisConfig.camera`; for a standalone `analyze(images, cfg)` call set
  `camera =` on the config (or let it be built from a MIC H5 file, below).

## Inputs, returns & artifacts

- **Input** — the raw image stack(s), supplied one of three ways:
  1. **In-memory**: pass the images to `analyze(images, cfg)` — a single 3D array
     (one dataset) or a `Vector` of 3D arrays (multiple datasets).
  2. **One file, split into datasets**: `DetectFitConfig(path = "data.h5",
     dataset_frames = [...])`.
  3. **Multiple files, one per dataset**: `DetectFitConfig(paths = ["d1.h5", "d2.h5"])`.
- **Returns** — `(smld, StepInfo)`; the `StepInfo.info` is a `DetectFitInfo`
  (`n_rois`, `n_fits`, `n_datasets`, `n_frames_per_dataset`, …).
- **Artifacts** (when `outdir` is set) — a detection overlay on sample frames
  and localizations per frame (`fit_quality.png` and `fit_overlay.png` come from the
  [Quality Filter](@ref) step); at `DEBUG` verbosity, per-frame detection movies.

## Concept

Two operations run back to back:

1. **Detection (SMLMBoxer).** The frames are filtered to enhance
   diffraction-limited spots and thresholded; local maxima become candidate
   molecules, and a `boxsize`×`boxsize` ROI is cut around each.
2. **Fitting (GaussMLE).** Each ROI is fit by **maximum likelihood** to a PSF
   model, returning the sub-pixel position, photons, background, and the
   Cramér–Rao-bound (CRLB) uncertainty of each — the `σ_x`/`σ_y` that the rest of
   the pipeline relies on (see [Data Model & Provenance](@ref)).

The detailed detection and fitting algorithms live in the SMLMBoxer and GaussMLE
documentation; this step composes them and handles datasets, files, and cameras.

After fitting, localizations with x or y outside the camera's first and last pixel
edges are removed, because edge ROIs can fit positions beyond the imaged field;
`DetectFitInfo.n_out_of_field` reports the total removed (including for ROI crops).

A dataset with no detected ROIs is skipped with a warning; its dataset index and
zero-fit info entry are retained. If no fits are produced across any dataset, the step
raises an error with suggestions for checking detection and camera settings.

## Configuration

`DetectFitConfig` embeds the two upstream configs and adds the data-source and
camera options:

| field | default | meaning |
|---|---|---|
| `boxer` | `BoxerConfig(boxsize=9, psf_sigma=0.135)` | detection config (ROI size, expected PSF σ in µm) |
| `fitter` | `GaussMLEConfig(psf_model=GaussianXYNBS(), iterations=20)` | PSF-fit config (model, iterations) |
| `camera` | `nothing` | the camera; injected by `AnalysisConfig`, or set for standalone use |
| `path` / `paths` | `nothing` | file-based sources (single file / one file per dataset) |
| `dataset_frames` | `nothing` | frame ranges that split a single file into datasets |
| `datasets` | `nothing` | subset of source slots to include |
| `h5_format` | `:auto` | `:auto`, `:smart`, or `:mic` (see [I/O & Resume](@ref)) |
| `pixel_size`, `qe` | `nothing`, `1.0` | build an SCMOS camera from MIC H5 calibration when `camera` is unset; only for a direct `analyze(cfg)`, since a pipeline's camera is `AnalysisConfig.camera` (setting these there is an `ArgumentError`) |

With `psf_sigma` set, `BoxerConfig`'s `min_photons` (default 500) is the detection threshold:
the photon count at which a noise-free spot centered on a pixel is just detected. A spot
centered on a pixel corner needs more, about 1.1 times as many photons when the PSF σ is 1.35
pixels and 1.5 times at 0.7 pixels.

Choose either `path` or `paths`. `dataset_frames` requires `path` to split one
file. These conflicting combinations raise `ArgumentError` at construction.

PSF models (from GaussMLE) include `GaussianXYNB`, `GaussianXYNBS` (free width),
`GaussianXYNBSXSY` (elliptical), and `AstigmaticXYZNB` (3D).

```julia
config = AnalysisConfig(
    camera = cam,
    steps = [
        DetectFitConfig(
            boxer  = BoxerConfig(boxsize = 9, psf_sigma = 0.130),
            fitter = GaussMLEConfig(psf_model = GaussianXYNBS(), iterations = 20)),
        # … subsequent steps …
    ],
)
(result, info) = analyze(image_stacks, config)
stepinfo(info, :detectfit).info    # the DetectFitInfo
```

## Output & interpretation

`DetectFitInfo` reports how detection and fitting went:

| field | meaning |
|---|---|
| `n_rois` | candidate ROIs found by detection |
| `n_fits` | raw fits returned by GaussMLE, one per fitted ROI, before cleanup |
| `n_nonfinite` | fits removed because a fitted value was NaN or Inf |
| `n_out_of_field` | fits removed because x or y lies outside the camera |
| `n_datasets`, `n_frames_per_dataset` | dataset/frame structure of the result |
| `fused_fits` | how crowded the movie is, and how many fits hold two molecules (below) |

The step returns `n_fits - n_nonfinite - n_out_of_field` localizations.

Sanity checks: `n_fits` equals `n_rois` (every ROI is fitted), so it says nothing
about fit quality by itself. Compare the retained count with `n_fits`: a large
share removed as `n_nonfinite` points to fits that diverged, often a
`boxsize`/`psf_sigma` mismatch or noise detections from a low detection threshold;
a large share removed as `n_out_of_field` points to many detections on the camera
edge or a camera whose pixel edges do not match the images. When cleanup removes
every fit the step warns with both counts. The overlay figure should show boxes
centered on real spots, not noise.

### Crowding and fused fits

Two molecules that emit in the same frame less than about three PSF widths apart are often fitted
as one. `stats.md` ends with what the fits say about it, also in `DetectFitInfo.fused_fits`. It
needs a model with a free width, such as `GaussianXYNBS`.

| line | field | meaning |
|---|---|---|
| Usual width of a single molecule | `usual_width`, `narrowest_width`, `widest_width`, `width_spread` | measured on the fits of each dataset, in microns; [the filter guide](filter.md) says how |
| Fits wider than a single molecule | `wide` | the share that `FilterConfig(psf_sigma = :single)` removes |
| Active molecules per µm² per frame | `density`, `local_density`, `counted` | over the image, and around the average molecule. Only the share `counted` of the fits is used: those with the width of one molecule, measured to within 20 % |
| Expected share of fits holding two or more molecules | `expected_fused` | from how often other molecules are seen, in any frame, within 3.6 widths of each molecule |
| p-value below 0.001 among isolated fits of usual width | `isolated_low_pvalue`, `n_isolated` | about 0.1 % for single molecules that the PSF model and the camera calibration describe |

**Expected share.** In simulated movies with a PSF width of 1.3 pixels it is right within a factor of
1.7, for molecules spread evenly and in clusters, up to 1 active molecule per µm² per frame. Above
that, more and more molecules are fused or missed, so the density and the share are lower bounds. With
a width of 1.7 pixels the share is up to 2 times too high.

**Edge of the illuminated area.** A visible edge is fitted as a row of wide spots in every frame. The
filter removes them, and they do not count as molecules. Some fits on the edge do have the width of a
molecule. They recur at the same places in every frame and raise the expected share, so look at
`detection_overlay.png` when a sparse movie is called crowded.

**p-value.** When more than 2 % of the isolated fits of usual width have a p-value below 0.001, the
report says that a p-value filter would remove single molecules too. Neighbors too dim to be detected
do this in crowded movies, and so does an uneven background. The other causes are a real PSF that is
not a Gaussian, which shows first in the brightest molecules, a wrong gain or offset, and motion
during a frame.

**Warnings.** The step warns when

- the usual width differs from `BoxerConfig(psf_sigma)` by more than 1.5 times. Either the setting is
  wrong, or most fits are not molecules. The lines on crowding are then left out;
- more than 4 % of the fits are expected to be fused (about 0.1 evenly spread active molecules per µm²
  per frame for a PSF width of 0.13 µm). BaGoL then reports many of them as extra molecules;
- more than 10 % are (about 0.3 molecules). Counts in clusters are then low: of the molecules on at the
  same time in a cluster at most one is counted, whatever the filter.

## Notes & caveats

- **Per-dataset processing.** Detection and fitting loop over datasets
  individually, so arbitrarily large acquisitions can be processed
  memory-efficiently. Frame numbers are **per dataset** — see
  [Multi-Dataset](@ref "Multi-Dataset Acquisitions").
- **GPU.** GaussMLE fits on the GPU (CUDA) when available; see its docs for
  GPU/CPU behavior and the per-model parameter sets.
- **Tune `boxsize` and `psf_sigma` to your optics** — they are the parameters
  that most affect detection quality.

## References

- **Detection.** F. Huang, *et al.* "Video-rate nanoscopy using sCMOS
  camera-specific single-molecule localization algorithms." *Nature Methods*
  **10**, 653–658 (2013).
  [doi:10.1038/nmeth.2488](https://doi.org/10.1038/nmeth.2488)
- **MLE fitting.** C. S. Smith, N. Joseph, B. Rieger, K. A. Lidke. "Fast,
  single-molecule localization that achieves theoretically minimum uncertainty."
  *Nature Methods* **7**, 373–375 (2010).
  [doi:10.1038/nmeth.1449](https://doi.org/10.1038/nmeth.1449)

See the [SMLMBoxer](https://github.com/JuliaSMLM/SMLMBoxer.jl) and
[GaussMLE](https://github.com/JuliaSMLM/GaussMLE.jl) documentation for the
detection and fitting algorithms and their full options.
