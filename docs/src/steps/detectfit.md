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
                                boxer = BoxerConfig(boxsize = 7, psf_sigma = 0.130, min_photons = 200),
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
     dataset_frames = [...], boxer = BoxerConfig(...))`.
  3. **Multiple files, one per dataset**: `DetectFitConfig(paths = ["d1.h5", "d2.h5"],
     boxer = BoxerConfig(...))`.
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
| `fitter` | `GaussMLEConfig(psf_model=GaussianXYNBS())` | PSF-fit config. A fit runs until it has converged; `iterations` only caps its steps (default 100) |
| `camera` | `nothing` | the camera; injected by `AnalysisConfig`, or set for standalone use |
| `path` / `paths` | `nothing` | file-based sources (single file / one file per dataset) |
| `dataset_frames` | `nothing` | frame ranges that split a single file into datasets |
| `datasets` | `nothing` | subset of source slots to include |
| `h5_format` | `:auto` | `:auto`, `:smart`, or `:mic` (see [I/O & Resume](@ref)) |
| `pixel_size`, `qe` | `nothing`, `1.0` | build an SCMOS camera from MIC H5 calibration when `camera` is unset; only for a direct `analyze(cfg)`, since a pipeline's camera is `AnalysisConfig.camera` (setting these there is an `ArgumentError`) |
| `psf_file`, `psf_z_range` | `nothing` | fit x, y and z with a learned PSF from a file; see [Learned PSF & Two Views](@ref) |
| `views` | `nothing` | a [`TwoViewConfig`](@ref), for a movie with two images of each molecule; see [Learned PSF & Two Views](@ref) |
| `gain` | `:map` | `:map` takes the gain of each pixel from the camera's gain map, `:uniform` one gain for all pixels; see [A gain map that does not fit](@ref) |

With `psf_sigma` set, `BoxerConfig`'s `min_photons` (default 500) is the detection threshold; see [Detection threshold](@ref).

Dead camera pixels are left out of detection and of the fits. In the maps of an `SCMOSCamera` a gain, quantum efficiency or read noise of 0 or `NaN`, or an infinite value, marks one.

**Which calibration a file gets.** With `pixel_size` and no camera, each file of `paths` is fitted with the calibration it holds; a file that holds none is fitted with the first
one's, with a warning. All files must have the same number of pixels. The result carries the camera of the first file selected, and the step's `config.toml` and the metadata of the
localizations (`camera_gain_by_dataset` and so on) hold the medians of gain, offset and read noise of every dataset. With a camera, as in every pipeline, that camera counts for all files. Detection then compares it with the calibrations in
the MIC files, and warns when the gain differs by more than 2 %, which changes the photon numbers by the same factor, or the offset by more than 5 counts, which changes the background.
Files with different calibrations can be fitted by themselves first:

```julia
(smld, info) = analyze(DetectFitConfig(paths = ["d1.h5", "d2.h5"], pixel_size = 0.1, qe = 0.8,
                                       boxer = BoxerConfig(boxsize = 7, psf_sigma = 0.135, min_photons = 200)))
(smld, _) = analyze(smld, FilterConfig(psf_sigma = :single, precision = (0.0, 0.05)))      # and the other steps
```

A camera on the `DetectFitConfig` of a pipeline wins over the pipeline's; detection warns when they differ. The step's `config.toml` records the camera of the fit.

Choose either `path` or `paths`. `dataset_frames` requires `path` to split one
file. These conflicting combinations raise `ArgumentError` at construction.

PSF models (from GaussMLE) include `GaussianXYNB`, `GaussianXYNBS` (free width),
`GaussianXYNBSXSY` (elliptical), and `AstigmaticXYZNB` (3D). A PSF that was learned from data is read from a file, `psf_file`.

```julia
config = AnalysisConfig(
    camera = cam,
    steps = [
        DetectFitConfig(
            boxer  = BoxerConfig(boxsize = 7, psf_sigma = 0.130, min_photons = 200),
            fitter = GaussMLEConfig(psf_model = GaussianXYNBS())),
        # … subsequent steps …
    ],
)
(result, info) = analyze(image_stacks, config)
stepinfo(info, :detectfit).info    # the DetectFitInfo
```

## A gain map that does not fit

The fit needs to know how strongly each pixel answers to light: neighbors that see the same light must come out with the same number of electrons. A gain map is mostly measured in another way, from the
variance of the counts against their mean, and that says how noisy a pixel is. The two agree when pixels differ only in their counts per electron. They do not when

- the camera evens out its pixels itself, by a factor for each. Even light then gives even counts, and the factor shows in the noise alone;
- the map was measured on few frames, and holds mostly its own noise.

In both cases the map adds differences between pixels instead of taking them away, and that moves the positions. The error belongs to the pixels, so it is the same in every frame: repeated positions agree
with each other, joining frames does not average it out, and no later step shows it.

Detection therefore compares the map with the images. Neighboring pixels see nearly the same light, so in the mean of many frames they differ mostly by their own gain. The report `stats.md`
says how much of the map's differences between neighbors that mean confirms: 100 % for a right map, 0 % for one that says nothing about how they answer to light. Below 50 % the mean image is
rougher with the map than without it. When it is below by at least 5 times its uncertainty, and the map adds at least 0.5 % to the differences between neighbors, a warning says so. Structure in the image,
few frames and dim light make the share uncertain, so there the check says nothing rather than something wrong. It takes about 0.1 s for each gain map.

`gain = :uniform` takes one gain for all pixels:

```julia
DetectFitConfig(gain = :uniform, boxer = BoxerConfig(boxsize = 7, psf_sigma = 0.130, min_photons = 200))
```

The gain is 1 over the mean of the map's counts per electron. Pixels more than a factor of 2 from the median are left out of the mean, and out of detection and fits like dead pixels: a broken pixel taken
for one like its neighbors moves the positions of molecules beside it by tens of nanometers. The offset stays that of each pixel, and so does the read noise in counts. The camera of the result and of the step's `config.toml` is the one with this gain. Without a warning, keep the map.

How far a wrong map moves the positions depends on the background. In simulated movies of molecules with 1400 photons per frame, on a camera whose pixels differ by 1 %, with a map that is
wrong by 3 % (nm; two thirds of the molecules lie within this distance of their place along each axis, after averaging over 150 frames):

| Background, photons per pixel | 20 | 100 | 250 |
|---|---|---|---|
| right map | 0.5 | 0.7 | 1.1 |
| wrong map | 1.4 | 3.0 | 5.9 |
| `gain = :uniform` | 0.7 | 1.1 | 2.1 |
| uncertainty of one fit | 6.2 | 9.3 | 13.1 |

For a simulated camera that evens out pixels which differ by 5 %, the map moved the mean positions by 1.6, 4.5 and 9 nm at a background of 10, 100 and 250. With `gain = :uniform` they were off by 0.5 to 0.9 nm,
no more than the noise of the mean. The exact description of such a camera is its gain map together with a quantum efficiency proportional to 1 over the counts per electron. It gives the same positions and uncertainties as one gain, to
within 1 %, in a fit that uses the quantum efficiency. This one uses it only to find dead pixels, so a map of the quantum efficiency does not help here.

More frames mend a map only in the second case. If the pixels of a camera do differ under even light, measure that: a gain for each pixel in proportion to 1 over its mean counts above the offset is what the fit needs.

A map that is right but lies wrong on the images gives the same warning: one that is turned, mirrored, or of another part of the sensor. So does an offset that is too low, in images with less light than the offset is off by. Check these
first.

## Detection threshold

`min_photons` is the photon count at which a noise-free spot centered on a pixel is just detected. A spot
centered on a pixel corner needs more, about 1.1 times as many photons when the PSF σ is 1.35
pixels and 1.5 times at 0.7 pixels. Dimmer molecules are lost, and no later step brings them back; with a threshold too near the noise, detection finds
spots where there is none. The default of 500 is right for few movies. Set 5 times the noise:

```julia
min_photons = 20 * (psf_sigma / pixel_size) * sqrt(b + r^2) / qe
```

with the background `b` in photoelectrons per pixel, the read noise `r` in electrons and the quantum efficiency `qe` (for an `IdealCamera`, `r = 0` and `qe = 1`), but at least 40 photoelectrons. The report `stats.md` gives this value,
your background, and how many times the noise your threshold is: run once, then set it.

| Background, photoelectrons per pixel | 10 | 30 | 60 | 200 |
|---|---|---|---|---|
| `IdealCamera` | 80 | 140 | 200 | 370 |
| `qe = 0.72`, read noise 1.6 electrons | 130 | 200 | 290 | 510 |

Both rows are for a PSF width of 0.13 µm and pixels of 0.1 µm. For images of an EMCCD that were halved (see the README's table of cameras), the background and the threshold are both in halved photons, as
`stats.md` gives them.

In a simulated movie of molecules with 1000 photons per frame on average, 0.1 of them on per µm², at a background of 50:

| `min_photons` | 100 | 150 | 200 | 300 | 500 |
|---|---|---|---|---|---|
| times the noise | 2.7 | 4.0 | 5.3 | 8.0 | 13 |
| localizations found | 95 % | 92 % | 88 % | 80 % | 62 % |
| false detections per 100 true localizations | 163 | 6 | 0.9 | 0.2 | 0.04 |

With fewer molecules the share of false detections is larger, because their number depends on the number of pixels.

**Box size.** Take boxes about 5 PSF widths wide, 7 pixels for the values above. Larger boxes hold more neighbors: in the same simulations boxes of 9 pixels gave more false and less exact fits, above all in
crowded movies. Astigmatic 3D spots are wider and need larger boxes.

For a dense movie, when `stats.md` gives more than about 0.3 active molecules per µm² per frame, boxes of 4 PSF widths, 5 pixels here, find more of the molecules. In simulated movies with 1 molecule on
per µm² they found 72 % of the molecules, not 58 %, when all were equally bright, and 57 to 64 %, not 51 to 54 %, when their brightness varied. The positions were 1 to 2 nm less exact. The other price is the filter: in so small a box
the width of a wide spot is too uncertain, so `psf_sigma = :single` removed 1 to 4 % of the fits of two molecules, not 36 to 64 %, and 14 to 18 % of the localizations stood for two molecules, not 10 to 12 %. Keep boxes of 5 PSF widths when molecules are counted
or grouped. At 0.3 per µm², which the report gives as 0.2, and below the small boxes gained little. One molecule is fitted in each box, so in such movies many that overlap are missed with any setting.

## Output & interpretation

`DetectFitInfo` reports how detection and fitting went:

| field | meaning |
|---|---|
| `n_rois` | candidate ROIs found by detection |
| `n_fits` | raw fits returned by GaussMLE, one per fitted ROI, before cleanup |
| `n_nonfinite` | fits removed because a fitted value or its uncertainty was NaN or Inf, as when a position, a width or a photon number ends at the limit of the fit |
| `n_out_of_field` | fits removed because x or y lies outside the camera |
| `n_datasets`, `n_frames_per_dataset` | dataset/frame structure of the result |
| `width_stats` | the usual width, how many fits are wider, and how crowded the movie is (below) |
| `gain_check` | whether the camera's gain map fits the images, `nothing` without a map; see [A gain map that does not fit](@ref) |
| `two_views` | how many molecules each view shows, and whether the registration is right; `nothing` for one view. See [Learned PSF & Two Views](@ref) |

The step returns `n_fits - n_nonfinite - n_out_of_field` localizations.

Sanity checks: `n_fits` equals `n_rois` (every ROI is fitted), so it says nothing
about fit quality by itself. Compare the retained count with `n_fits`: a large
share removed as `n_nonfinite` points to fits that ended at a limit, often a
`boxsize`/`psf_sigma` mismatch, noise detections from a low detection threshold, or single bright pixels of the camera (a few in a thousand are usual);
a large share removed as `n_out_of_field` points to many detections on the camera
edge or a camera whose pixel edges do not match the images. When cleanup removes
every fit the step warns with both counts. The overlay figure should show boxes
centered on real spots, not noise.

### Width and crowding

Two molecules that emit in the same frame less than about three PSF widths apart are often fitted
as one. `stats.md` ends with what the fits say about it, also in `DetectFitInfo.width_stats`. It
needs a model with a free width, such as `GaussianXYNBS`.

| line | field | meaning |
|---|---|---|
| Usual width of a single molecule | `usual_width`, `set_width` | measured on each dataset, in microns, near the `psf_sigma` that detection was set to; [the filter guide](filter.md) says how |
| Fits wider than a single molecule | `wide` | the share that `FilterConfig(psf_sigma = :single)` removes |
| Active molecules per µm² per frame | `density` | in the first, middle and last tenth of the frames, over the whole image. Counts the fits with the width of one molecule, measured to within 20 % |
| p-value below 0.001 among isolated fits of usual width | `isolated_low_pvalue`, `n_isolated` | about 0.1 % for single molecules that the PSF model and the camera calibration describe |

**How crowded is too crowded.** In simulated movies with a PSF width of 0.13 µm and molecules spread
evenly, 1 % of the fits hold two or more molecules at 0.03 active molecules per µm² per frame, 3 to 4 % at
0.1, 10 % at 0.3 and 30 % at 1. The report counts fits, so it is low when molecules are fused or too dim
to be measured: it gives about 0.15 at 0.3 and 0.4 at 1 when their brightness varies. In clusters the
density is higher than over the image. A movie that starts dense has most of its fused fits at the start.

**Edge of the illuminated area.** A visible edge is fitted as a row of wide spots in every frame. They count
in the share of wide fits, and hardly in the density. When few molecules are left, such as at the end of a
movie that bleaches, they can shift the usual width.

**p-value.** When more than 2 % of the isolated fits of usual width have a p-value below 0.001, the
report says that a p-value filter would remove single molecules too. Neighbors too dim to be detected
do this in crowded movies, and so does an uneven background. The other causes are a real PSF that is
not a Gaussian, which shows first in the brightest molecules, a wrong gain or offset, and motion
during a frame.

**Warning.** When the usual width is not found, the report says why, most often because
`BoxerConfig(psf_sigma)` is not the width of the spots. It also says so when the widths are so uncertain that the usual one may be too small.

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
