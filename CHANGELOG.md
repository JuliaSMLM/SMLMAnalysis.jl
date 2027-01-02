# Changelog

All notable changes to SMLMAnalysis.jl are recorded here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/). Before 1.0, a release that raises
the last number (0.1.Z) is non-breaking; one that raises the middle number
(0.Y.0) may break.

## [Unreleased]

### Added

- `DetectFitConfig(psf_file = "psf.h5")` fits x, y and z with a PSF learned from data, as PSFLearning or
  MicroscopePSFs saves it. `psf_z_range` sets the range of z. In simulated movies of isolated molecules
  with 3000 photons the errors were the best possible ones to within 5 %: 4, 4 and 9 nm in x, y and z.
- `DetectFitConfig(views = TwoViewConfig(...))` analyzes movies with two images of each molecule, the two
  polarizations behind a beam splitter or two focal planes, on one camera or on two. Molecules are detected
  in both views, paired, and fitted in both images at once. A molecule that is bright in one view only is kept.
  Each run checks the registration between the views with molecules fitted in each view by itself, and warns when
  it is wrong; in simulated movies of 216 molecules it noticed errors of 15 nm. `stats.md`, two new figures and
  `DetectFitInfo.two_views` give the numbers. Saved files keep the background of the second view. The guide has a
  page on both, "Learned PSF & Two Views".
- Frame connection takes 3D localizations (SMLMFrameConnection 0.4.1): it links in x, y and z and gives 3D tracks.
  Its calibration has a scale of its own for z, which `stats.md` and `info.toml` report. It stopped with an error before.
- The grouping step takes localizations with a z position. It groups them by x and y, as `BaGoLConfig` can, and says
  that z was left out. It stopped with an error before.
- Detection compares the camera's gain map with the images, and warns when the map does not fit them. A
  gain taken from the variance of the counts against their mean says how noisy a pixel is, not how strongly
  it answers to light. The two differ when the camera evens out its pixels itself, or when the map was
  measured on few frames. Such a map moves the positions by the same amount in every frame, by up to 9 nm
  in simulated movies of pixels that differ by 5 %, and no later step shows it. In the mean of the frames
  neighboring pixels must differ as the map says; the warning comes when they are more alike without the
  map than with it. `stats.md` gives the numbers, and `DetectFitInfo.gain_check` holds them.
- `DetectFitConfig(gain = :uniform)` takes one gain for all pixels instead of the camera's gain map, and
  keeps the maps of offset and read noise. Pixels whose gain lies more than a factor of 2 from the median
  are left out like dead ones. The default, `gain = :map`, changes nothing.

### Fixed

- The drift report with `quality = :joint` of SMLMDriftCorrection 0.2.12 on registered datasets. That fit
  cuts the datasets into chunks by itself, and the report took the drift of each chunk from the chunk's own
  first frame, so `max_drift_nm` came out too small. It is taken from the first frame of the dataset, as the
  report says. Positions were not affected. The warning that `chunk_frames` and `n_chunks` have no effect
  on registered datasets no longer comes with this fit, which uses them.

## [0.3.0] - 2026-12-26

Four things that ran in 0.2.0 now stop with an error:

- **A 3D analysis with a `BaGoLConfig` step.** 0.2.0 grouped the localizations of an astigmatic fit in 2D, and wrongly. Leave the step out of a 3D analysis.
- **BaGoL with `se_adjust = :auto`, the default, when the localizations scatter by about 8 nm or more beyond their uncertainties.** Measure this extra error on molecules that lie well apart and give it as a number in µm, `BaGoLConfig(se_adjust = 0.012)` for 12 nm, or pass `0.0`.
- **`GaussMLEConfig(device = ...)`.** Write `backend = :cpu`, `:gpu` or `:auto`.
- **`k_on`, `k_off`, `k_bleach`, `p_miss` and `initial_density` in the info of the frame connection step.** They were wrong and are gone, also from its `info.toml`. Nothing replaces them, because the tracks do not tell them: where two molecules overlap, one hides the other, and that looks like the end of a blink. Do not use these values from the folders of an earlier version.

Several settings that 0.2.0 ignored without a word stop with an error too, which names them. So do images whose number of pixels is not their camera's, and a `NaN` in an image, except in a dead pixel. Other scripts run without a change, and these results differ from those of 0.2.0; the entries below give the details:

- **Fits** run until they have converged (GaussMLE 0.5), so positions, photons, widths, uncertainties and p-values change a little. Leave `iterations = 20` out of a script, since it now stops some fits too early, and set a window on the width, `FilterConfig(psf_sigma = (0.10, 0.16))`, again.
- **Detection** finds more spots at the same `min_photons`: the threshold is now the photon count it says, where 0.2.0 needed about 1.19 times as many. The default box is 9 pixels, not 11.
- **Fits outside the camera** are dropped.
- **Several MIC files** in one run are fitted each with its own calibration. Photon numbers of 0.2.0 are wrong for the files whose gain differs from the first one's.
- **Frame connection** (SMLMFrameConnection 0.4) decides links by what the data show, so tracks change in every data set. With its calibration on it gives larger uncertainties than versions before 0.3.5 where those of the fits are too small.
- **Drift correction** (SMLMDriftCorrection 0.2.11): run it again for samples whose sites are seen many times (DNA-PAINT, DNA rulers), for datasets with about 1,000 localizations or fewer, and for registered datasets that share only a few beads. Earlier versions could be tens to hundreds of nanometers off there, without a sign. The new version finds many wrong corrections itself and warns, but not all.
- **The intensity filter** gives no estimate of the share of doubles where its model does not describe the data. The localizations it keeps are the same.
- **The density filter** with `min_neighbors = :auto`, its default, keeps many more molecules.
- **Cross-correlation** of cameras that see different fields is 1 for unrelated channels. It was 0.25 to 0.5 where the first camera saw more than the second, and up to 1.3 where it saw less.

### Added

- `FilterConfig(psf_sigma = :single)` drops fits that hold two molecules: those wider than a
  single molecule by more than three uncertainties. The width of a single molecule is measured on
  each dataset, as the most common one within 1.5 times the `psf_sigma` that detection was set to; a
  number, `FilterConfig(psf_sigma = 0.13)`, gives it in microns. In simulated movies with 0.03 to 0.3
  molecules per µm² per frame it removes about 70 % of such fits and at most 2 % of the
  fits of one molecule, where a cut on the p-value takes 17 % of these at 0.3. The filter warns, in the
  log and in its `stats.md`, when the width is not found, when a given width is far from the detection
  setting, and when it drops more than a quarter of a dataset or of a tenth of its frames. A dataset without a usual width is kept whole,
  also when only one of the widths along x and y is missing. Off by default; the filter
  guide gives its limits.
- The detection report (`stats.md`, `DetectFitInfo.width_stats`) gives the usual width, the share of
  fits `psf_sigma = :single` would remove, the density of active molecules at the start, middle and
  end of the movie, and whether a p-value filter would remove single molecules. The localizations do
  not change; their metadata gains `"detection_psf_sigma"`.

- DetectFit warns when a camera's counts are given with a camera that takes them for photons: an `IdealCamera`, or an `SCMOSCamera` without its
  offset and gain. It recognizes counts by their type, unsigned integers, and by their source, a MIC or SMART file. It also warns when images are less
  noisy than the camera model allows. Such runs gave photon numbers wrong by the camera's gain without a sign of it. Counts converted to
  `Float32` are recognized only by their noise, and only over a low background.
- DetectFit's `stats.md` says how many times the noise the detection threshold `min_photons` is at the fitted background, and what 5 times is. The log says so
  when the threshold is above 10 times, where dim molecules are lost, or below 4, where noise is detected.
- The drift log no longer calls every large shift between chunks accumulated drift: a chunk with few localizations can be laid on the wrong structure.
- The messages for a TIFF opened with TiffImages say how to get its counts, both for its gray pixels
  and for the fractions from 0 to 1 they turn into.
- DetectFit warns when the camera's gain or offset is not that of the calibration in a MIC file it is used for. The detection step's `config.toml` records the camera of the fit, and a
  camera with calibration maps is recorded with their medians.
- A pipeline into a folder that an earlier run used names the files in the step folders that it did not write, in a warning and in `summary.md`. They stayed there without a word, such as the
  localizations of a run with `Checkpoint.ALL` beside the reports of a later run without it. A run for several channels gives the warning too. `summary.md` says from the start that the run has not
  finished, so that after a failure the summary of an earlier run does not stand for it.

### Changed

- Requires GaussMLE 0.5 (was 0.4). Every fit runs until it has converged, where 0.4 took 20 steps and stopped short for some,
  so positions, photons, widths, uncertainties and p-values change; p-values come from Pearson's chi-squared statistic. The default
  `fitter` no longer sets `iterations = 20`, and nor should scripts: it is now a limit that some fits reach before they converge.
  A fit whose position, width or photon number ends at its limit has an infinite uncertainty and is removed, as are the fits of single bright pixels; `stats.md` counts these fits and those that
  converged, and the log warns only when they are more than 1 % of all. `GaussMLEConfig(device = ...)` is gone: write `backend = :cpu`, `:gpu` or `:auto`. A window on the width, such as `FilterConfig(psf_sigma = (0.10, 0.16))`, that was set on results of 0.2.0 can drop more fits, because fitted widths now scatter
  as far as their uncertainties say: set it again. The GaussMLE change log lists the rest.
- Requires SMLMBaGoL 0.5 (was 0.4). `BaGoLConfig` has the same settings. Two kinds of analysis now stop at this step with an error. One is an analysis of localizations with a z position, whose groups 0.4
  did not make right: leave the step out. The other is a run with `se_adjust = :auto`, the default, whose localizations scatter by about 8 nm or more beyond their uncertainties, which cannot be told from molecules
  that lie very close together: measure the extra error on molecules that lie well apart and give it as a number in µm, or pass `0.0`. In a field with too few localizations to measure it the step warns and goes on with 8 nm. The search for the extra error is much faster when molecules blink many times:
  with 96 simulated molecules of about 100 blinks each a run took 35 to 50 s and found 96, where 0.4 had not finished after 15 minutes on one thread.
- `IntensityFilterConfig`: `p2_estimate` is `nothing` unless the model behind it describes the photon counts and
  there are at least 5000 localizations of molecules that do not differ too much in brightness. The model takes the counts of single molecules for a Gamma distribution; for
  blinking molecules, which do not follow one, the estimate was near zero whatever the true share of doubles. The new field `p2_misfit`
  of the step's info says how well the model fits. Where there is an estimate it moves a little: the model of doubles was half a bin off. The filter warns when the share it finds exceeds `1 - rate_percentile`, since
  most doubles then pass. Which localizations are kept has not changed.
- `FilterConfig` throws `ArgumentError` at once for a `psf_sigma` symbol it does not know; the
  error came when the filter ran.

- SMLMAnalysis takes its data types (emitters, cameras, SMLD containers and the extension
  hooks `AbstractCamera`, `AbstractSMLMConfig`, `AbstractSMLMInfo`) from SMLMCore, and reads
  MIC and SMART camera files through SMLMio, in place of SMLMData. Requires SMLMCore 0.1.1
  and SMLMio 0.1.1; an environment that also holds SMLMData needs SMLMData 0.7.2 or later.
  - The exported names are unchanged. The types are the same objects SMLMData 0.7.2 and later
    re-export, so `SMLMData.BasicSMLD` and the camera types still match SMLMAnalysis's.
    SMLMData does not re-export the MIC and SMART readers; they come from SMLMio, and
    SMLMAnalysis re-exports them.
  - SMLMData is no longer a dependency. Code written for 0.2.0 that reaches its functions through this package, such as `SMLMAnalysis.SMLMData.filter_roi`, still works: the name now
    stands for SMLMCore, and will go in 0.4. Write `SMLMAnalysis.SMLMCore.filter_roi`. Only the readers and writers of smite files are not found by that path; they are in SMLMio.
  - `IdealCamera` given pixel ranges (SMLMCore 0.1.1) throws `ArgumentError` for a range that
    starts anywhere but 0 or 1 (a crop such as `101:200`); such a range silently gave a camera
    at 0 µm. Build a cropped camera from its pixel edges.
  - The readers keep their names and arguments; SMLMio 0.1.1 checks their input more strictly
    (see its CHANGELOG). `has_calibration` is `true` only when the `Calibration` group holds all
    three maps (`CCDOffset`, `CCDVar`, `Gain`); an empty or partial group gave `true`. An unknown
    file format, a block that cannot be found or read, and `max_frames` or `max_blocks` below
    their minimum throw `ArgumentError`, where they threw `ErrorException` or `BoundsError` or,
    for `max_frames = -1`, returned an empty stack. The format check (MIC or SMART) is public as
    `detect_h5_format`.
- Requires SMLMBoxer 0.4.1 (was 0.3). **The same `min_photons` detects more spots**, also at its
  default of 500: with `psf_sigma` set it is now the photon count at which a noise-free spot
  centered on a pixel is just detected, where 0.3 needed about 1.19 times as many. In a
  simulated movie with `min_photons = 300`, 4 % more spots were found, and all the earlier ones
  among them. To detect as before, multiply `min_photons` by 1.19 (`IdealCamera`) or 1.12
  (`SCMOSCamera`), the factors for a PSF σ of 1.35 pixels. With an `SCMOSCamera` some spots
  near the threshold still differ, because 0.4 corrects the units of the read noise. Images
  whose size is not their camera's throw `DimensionMismatch`; their positions were wrong.
- The drift-correction `stats.md` reports the entropy's decrease from the first iteration to
  the last (`Decrease`), in place of a percent improvement, which has no meaning for an
  entropy near zero or below it.
- The `DetectFitConfig` default detection box is now 9 pixels (was 11). This changes
  results for callers that rely on the default; pass `BoxerConfig(boxsize = 11, ...)` to
  keep the old behavior.
- DetectFit drops fits whose position lies outside the camera. GaussMLE lets a fit move
  1.5 pixels past its box, so a box on the camera edge could return a position outside the
  image, with an uncertainty of hundreds of nanometers. The count is `n_out_of_field` in
  the DetectFit info, its log line and `stats.md`.
- `DetectFitConfig` now throws `ArgumentError` when `camera` is given together with
  `pixel_size` or `qe != 1.0`. Those values were ignored before; build the camera with
  `build_camera_from_mic_h5(path; pixel_size, qe)` instead.
- Requires SMLMFrameConnection 0.4 (was 0.3) and SMLMDriftCorrection 0.2.11 (was 0.2.9),
  whose reports the documentation describes. Results change with them:
  - Frame connection decides links by what the data show, not by fitted rates, so tracks change in every data set. In its simulations of localizations fewer blinks are split into several tracks and,
    in dense data, fewer neighbors are joined; in a dense movie that is detected and fitted both stay about the same, because overlapping images cut the blinks. The log warns when linked localizations scatter 1.3 or more times as far as their uncertainties allow.
  - The step's info has no `k_on`, `k_off`, `k_bleach`, `p_miss` and `initial_density` any more, and `info.toml` has no such keys: they were wrong, and the tracks do not tell them.
    `stats.md` and the figure `track_histogram.png` gave one over the mean track length as `k_off`, which is not the rate; it is gone from both. `stats.md` gives `uncertainty_scale` instead.
  - Frame connection with `calibration` on gives larger uncertainties where the fits'
    own are too small. Versions before 0.3.5 left most of that error uncorrected: for simulated
    localizations scattered 1.3 times wider than their reported uncertainty, plus 5 nm of
    motion, the mean combined uncertainty goes from 5.1 to 6.5 nm. Uncertainties that were
    already right stay as they were.
  - Drift correction counts each localization's own term in the score of its fit. Without it the drift could come out wrong by tens to hundreds of nanometers where sites are seen many times
    and a few localizations, such as false ones, have no neighbor.
  - Drift correction aligns registered datasets by a different overlap score, so shifts between datasets can differ, and finds the shifts of datasets that share only a few beads. It warns when nothing in the
    data shows that a shift is right, and when stretches of the corrected data lie beside the rest.
  - Drift correction in chunks also takes single fits and 3D localizations; it stopped with an error on them.

### Fixed

- `analyze(DetectFitConfig(paths = ..., pixel_size = ...))` fits each MIC file with its own calibration. It used that of the first file for all, also when `datasets` left
  that file out, so photon numbers were wrong by the ratio of the gains. A file without a usable calibration is still fitted with that of the first file selected, now with a warning. The gain,
  offset and read noise of each dataset are recorded.
- A camera on `DetectFitConfig` that differs from the pipeline's in gain, offset, read noise or quantum efficiency gives a warning; only different pixels did.
- DetectFit with an output folder no longer hangs, after all the fitting, on a movie with more than about a thousand spots in a frame. The figures with the detected boxes take a second or two for them, not minutes.
- The filter no longer draws its boxes on the images of an earlier run in the same folder when the detection step saved none.
- The half-life of the localizations per frame, in the detection report and the figure, is fitted to the counts themselves. It was fitted to counts smoothed over 101 frames, or a fifth of a
  short movie, which made a fast decay too slow with a good R²: in simulated movies 2.9 times at a half-life of 10 frames, 1.2 times at 50, 2 % at 200. None is given when a constant describes the counts
  about as well: up to 16 of 100 movies without a decay got one.
- The frame connection figure `drift_jitter.png` no longer has its panel "Cumulative Drift from Linked Emitters". It added up the localization errors of every frame, so it wandered off by hundreds of
  nanometers without any drift. The figure now shows the range that these errors explain, which widens as molecules bleach.
- The README of a multi-channel run names the colors that each composite was drawn with. It gave the run's colors also when a `CompositeRenderConfig` had its own.
- The drift report's figure of the residual between datasets shows every dataset. Rounding left out the last of 8, 15, 24 and other numbers of datasets, and above 40 neighbors were averaged.
- Cross-correlation gives no bin beyond `r_max` when `r_max / dr` is a whole number that rounding puts a little higher, as for 0.07 and 0.01. At distances beyond half the field's diagonal, which needs a field
  under 1.4 µm at the default `r_max`, it no longer falls below 1 for unrelated channels. Beyond the field's diagonal, where there is no pair, it is `NaN`, not 0.
- The intensity filter counts the share of localizations above its tail threshold; it read it from a histogram, up to a bin off. `p2_method = :tail` changes with it, by about as much.
- `WidthStats.usual_width` has an entry for a dataset without fits, as documented. The filter's overlay uses the pixel size along y for y.
- The figure `track_histogram.png` of the frame connection has one bar for each number of localizations. Its bars lay between the whole numbers.
- The p-value panel of `fit_quality.png` reaches down to 0.0001 at least, with all smaller values in its first bar, gives the share below 0.001, and names its red curve.
- Documentation: the Voronoi clustering is no longer called SR-Tesseler. It takes each localization's own cell, SR-Tesseler the cell with its neighbors, and the clusters differ. The tutorial's calibration example ran on a variable that did not exist yet, and its second filter left out the limit on failed fits; the filter guide's cut at the image edge removed everything
  on a cropped camera.
- The README, the tutorial and the data-loading example use an `SCMOSCamera` for the counts of a camera; they used an
  `IdealCamera`, which takes them for photons. They show how to load a TIFF.
- The drift report no longer gives the residual correlation, nor the figure its bars. It sees only a trend linear in
  frame number, which every fit removes, so it could prefer a wrong correction.
- The frame connection report prints the calibration's warning whenever there is one; it did so only when the
  calibration was skipped.
- The intensity filter's page no longer calls its estimate of the share of doubles unbiased, nor says to drop the
  filter when it is near zero. It gives the shares of doubles and of single molecules that the filter removes, and
  says to put the width filter, `FilterConfig(psf_sigma = :single)`, before it.
- The quick start, the tutorial and the examples set the detection threshold from the background, 5 times the noise, with boxes of 7 pixels and the filter
  `psf_sigma = :single, precision = (0.0, 0.05)`, which drops fits of two molecules and failed fits. They used the default of 500 photons and a filter on photons and precision, which together lost most of the molecules
  in simulated movies. The default itself has not changed. The detection page has the rule and what it finds.
- The quick start and the detection page give a smaller box for dense movies, and what it costs.
- The quick start, the tutorial and the examples no longer set `precision = (0.0, 0.007)`. It removed dim molecules, and at the
  edge of the image, where only part of a spot is seen and the position is less certain, bright ones too. The filter's page explains this, and how
  to drop beads.
- **The density filter with `min_neighbors = :auto`, the default, no longer drops most molecules.** It looked for a valley in the histogram of neighbor
  counts and took the molecule seen most often for the clustered population: in simulated movies of blinking molecules it removed up to 98 % of
  their localizations. It now compares with the neighbors that random places in the field have, where false localizations fall, and removes at most
  1 % beyond what these explain; when nothing tells the two apart, it warns and keeps everything (threshold 0). `stats.md` gives the share of false
  localizations. Results with `:auto` change; a number for `min_neighbors` does what it did.
- `CrossCorrConfig` with cameras that see different fields gives g(r) = 1 for unrelated channels. It counted localizations of the first channel where the second
  camera does not look, so that unrelated channels read 0.25 to 0.5 at every distance, as if they avoided each other. Where the second camera saw more than the first, they read up to 1.3 at 1 µm, as if they attracted each other. Equal fields give the same result as before. `CrossCorrInfo.area` is the
  field of the second channel's camera.
- A dead camera pixel is left out of detection and of the fits: one with a gain, quantum efficiency or read noise of 0 or `NaN` in the camera's maps, or with an infinite value or an offset of `NaN`. Detection took a pixel of gain 0 in the calibration of a MIC file for a bright one and found false spots around it.
- The guide corrects the drift of one long movie with `degree = 3` in chunks of 2500 frames; `degree = 2` over the whole movie left
  tens of nanometers in simulated movies. The drift page says how many localizations chunks need, and when the entropy can choose between
  settings.
- The photobleaching fit in the DetectFit `stats.md` and on the localizations-per-frame plots counts frames without a localization as zero, and its offset and amplitude are reported to three digits, not whole numbers. It left them out, so sparse data seemed to level off near one localization per frame: the fit gave a false offset, and a decay rate that was too high.
- Drift correction reports the acquisition's own dataset count when `chunk_frames` or `n_chunks` splits a `:continuous` dataset; `stats.md` and the step summary counted each chunk as a dataset. Reports and plots say "chunk" for `chunk_frames` as they did for `n_chunks`.
- Drift correction warns when `chunk_frames` or `n_chunks` is set with `dataset_mode = :registered` (the default), where they have no effect.
- `IntensityFilterConfig` throws `ArgumentError` for an unknown `field_mode` or `p2_method`. Any `field_mode` other than `:uniform` ran the Gaussian field.
- A composite render called directly, `analyze(smlds, CompositeRenderConfig(colors = ...))`, uses the config's colors when no `colors` keyword is given, or the default palette when neither is set; it threw an `AssertionError`.
- Filtering an empty set of localizations at `Verbosity.DETAILED` no longer throws. `detailed_stats.md` has a row for the `psf_sigma`, `z` and `sigma_z` criteria, and `stats.md` lists `z` and `sigma_z`.
- Cross-correlation with `edge_correction` on (the default) uses only localizations inside the camera field. Drift correction or alignment can move some outside it, where a pair could count 100 times: independent random channels gave g(r) well above 1 at short distances. `n_a` and `n_b` are the localizations used; the log and `stats.md` say how many were left out, and a channel with none to correlate warns.
- `multi_target_config.toml` parses when the output folder's path holds a quote or a backslash, as every Windows path does.
- The sample frames of the detection and fit overlays are spread over all datasets when there are more than 12; they came from the first 12. With datasets of unequal length, their frame numbers follow the rule the filter step uses, so boxes match their own fits.
- DetectFit warns when it is given images and a `path` or `paths` that it does not use, and when its own camera has other pixels than the pipeline's.
- Frame connection reports a compression of 0 in every output when `track_length` drops every track.
- A step placed before `DetectFitConfig` throws an `ArgumentError` that names the step and its input; it reported a missing `camera` keyword, also when the pipeline had a camera.
- Clustering, spatial statistics, edge classification and BaGoL write `config.toml` and `info.toml` at every verbosity, as the other steps do; below `Verbosity.STANDARD` their settings were not recorded. The filter step writes `info.toml`.
- Documentation: `HopkinsConfig` uses the cell mask only with `region = :metadata`; a render colors by cluster only with `color_by = :id`; the calibration's `sigma_motion` is `sqrt(A/2)`; cross-alignment `shifts` are subtracted; and other pages that named a wrong default, file, export or error now match the code.
- `save_smld` also stores each intra-dataset drift model's own frame count
  (`intra_n_frames`), which `load_smld` reads back into `metadata["drift_correction"]`; only
  the first model's count was stored. SMLMDriftCorrection releases so far give every model the
  same count; a model whose counts differ now round-trips. Older readers ignore the entry, and
  the file format stays 1.3.
- A result loaded with `load_smld` and saved again keeps this save's format version, package
  version and save time: `save_smld` no longer copies the loaded file's entries into the new
  file's user metadata, and `load_smld` gives a file's own header precedence over them.
- `save_smld` passes HDF5's `deflate` keyword in place of the deprecated `compress`, with the
  same compression; with deprecation warnings on (as under `Pkg.test`) it no longer warns.
- DetectFit skips datasets with no detections while retaining their dataset indices and fit info; all-empty runs report the detection settings error.
- Quality filtering and diagnostics support emitters without p-values; requesting `pvalue` filtering warns and skips that criterion.
- DetectFitConfig rejects conflicting data-source keywords (`path` with `paths`, or `dataset_frames` without `path`) instead of silently ignoring them.
- `Checkpoint.END` saves the last localization checkpoint when rendering or statistics steps follow it. A user-defined step still counts as a checkpoint writer, as documented in Extending the Pipeline.
- Under `Checkpoint.END`, a run whose last checkpoint-writing step is a user-defined step that saves nothing into `outdir` no longer ends with no checkpoint: the pipeline saves that step's output as `smld.h5` in its step directory. If that save fails, the run warns and still completes.
- FFTA 0.3.2 is excluded. That release, loaded through Makie, conflicts with FFTW and breaks drift's cross-correlation: `method = :fft` alignment crashes, and drift silently loses its cross-correlation start. FFTA 0.3.3 fixes the conflict (JuliaMath/FFTA.jl#146) and is allowed, as are versions before 0.3.2.
- `save_smld` records the emitters' own number type, taken from the coordinate field, instead of the camera's, so a result reloads as it was saved.
- `FilterConfig.psf_sigma`, `CompositeRenderConfig.clip_percentile` and `DensityFilterConfig.min_neighbors` accept whole-number input, as the other ranges already did.
- A MIC frame range reads only the blocks it overlaps; a range late in a file read every earlier frame into memory. One-frame blocks stored as 2-D datasets still load.
- The fit overlay colors fits rejected by the `z` (blue) and `sigma_z` (magenta) filters; they were drawn as passing.
- With `outdir`, the log-file tee forwards to the caller's logger only what that logger accepts: a run under `NullLogger()` no longer throws, an Error-level logger no longer receives Info lines, and `log.txt` keeps every message it recorded before.
- `build_camera_from_mic_h5` on a MIC file without a Calibration group throws `ArgumentError` naming the missing entries and the camera to pass instead, not a `KeyError` from HDF5.
- The docstring, README and documentation examples set `psf_sigma` with `boxsize`; without it, detection had no threshold and boxed every local maximum.
- DetectFit warns when cleanup removes every fit, with the counts removed as non-finite and as outside the camera.
- Diagnostic plots no longer throw when their data has a single value (a flat sample frame in the detection or fit overlay, or constant photon counts in the intensity-filter figures) with Makie older than 0.24.14.
- The color range of a diagnostic plot stays finite and distinct when the data's value is too large for Makie's single-precision range (above about 3.4e38).
- Filter and intensity-filter figures no longer throw on axis limits that collapse to one value or go infinite: one localization, zero background, zero photons, or an open filter bound such as `FilterConfig(precision = (0, Inf))`. An open bound draws no rejected region.
- The filter p-value panel no longer throws when every p-value is 1, and its bars, density axis and limits use the same bin edges.
- The filter precision panel no longer throws when every precision is above its 1 µm display cutoff.
- The detection and fit overlays no longer throw on sample frames that contain NaN pixels, as a dead pixel can; the contrast stretch uses the finite pixels.
- The fit overlay applies an explicit `FilterConfig(psf_sigma = (0, hi))`: fits the filter rejects for PSF width are drawn cyan, not green. Only `:auto` is skipped when no PSF-width mode can be found.
- The filter figures draw every bound that rejects a fit, and the fits it rejects: an upper photon bound, a lower `sigma_z` bound, an upper p-value bound and the anisotropic PSF bounds were applied but not shown, and a shaded region could hold none of its rejected fits because the histogram stopped at the data's 2-98% range. Each fit is now placed by the filter's own test on its original value: a shaded region holds exactly the fits that side of the range rejects, every bound is a bar edge, and bars are drawn on the exact edges. Rejected fits beyond the axis are counted in the end bar; passing fits outside the panel's view are clipped, as before. The panel title names every other fit not drawn where it sits: rejected fits with a NaN value (a NaN p-value, which DetectFit keeps), rejected fits a transform leaves no place for (p = 0 under an upper p-value bound of 0), and passing fits at coincident bounds (panels that overlay σ_x and σ_y count each component's values by name); and it names a rejecting bound too large to draw, including a lower precision bound. A positive lower `z` bound or negative upper one no longer falls outside the view. A lower precision bound is a dashed line, not a shaded region, because the filter tests the larger of σ_x and σ_y.
- The fit overlay legend prints each range exactly as the filter tests it, in the filter's units (μm for precision and PSF width), including the p-value range (which a NaN p-value also fails), the PSF-width bounds the filter applies, and ranges that reject everything. It and the photon panel no longer throw on a photon bound or count too large for an integer, such as `FilterConfig(photons = (200, 1e20))`. The legend wraps to the figure's width, and the figure widens when a frame is too narrow for it, so a long legend (the tutorial's filter with `psf_sigma = :auto`) is no longer cut off.

## [0.2.0] - 2026-10-21

### Breaking

The SMART and MIC H5 readers follow the lab image layout (decision 0040): images load as
`[y, x]` then frame (first index = row = y) and camera maps as `(ny, nx)`. Some files now
load transposed relative to 0.1.1, so x and y swap in results computed from them. Positions,
renders, overlays and anything else that depends on orientation change; distances,
densities, cluster and track statistics do not. Do not mix such results with 0.1.1 output
without swapping x and y.

- MATLAB-era SEQ files (MIC, written by `MIC_SEQ_SRcollect`): data and calibration maps now
  load as `[y, x]`; 0.1.1 loaded them `[x, y]`.
- SMART files written after 2026-01-29 (tagged `dimension_order`): `smart_h5_to_array` and
  file-based detectfit now return `[y, x]`; 0.1.1 transposed them to `[x, y]`.
- SMART files written before 2026-01-29 (untagged): `load_smart_h5` now converts them to
  `[y, x]`; 0.1.1 returned the stored `[x, y]`. `smart_h5_to_array` and file-based detectfit
  already returned `[y, x]` for these files and are unchanged.
- SEQv2 files from MicroscopeSeqSR load as stored, as in 0.1.1.
- Camera maps must be `(ny, nx)` of the data: a calibration map of another size, or an
  unrecognized `dimension_order`, throws `ArgumentError`.

### Changed

- How a file's stored layout is decided: a dataset's `dimension_order` attribute wins,
  matched on exact spellings (`"y,x,frame"`, `"y,x"`, `"y,x,z"`, `"HWN"`, `"HW"` are
  `[y, x]`; `"x,y,frame"`, `"x,y"`, `"x,y,z"` are `[x, y]`). Untagged SMART files are
  legacy `[x, y]`. An untagged MIC file is `[y, x]` only when its `Metadata` `Writer` starts
  with `MicroscopeSeqSR`; otherwise it is legacy MATLAB `[x, y]`. Legacy data and maps are
  converted together, once, at load. An untagged map takes its file's data layout.
- The tag of every MIC block is checked before any block is read, including with
  `max_blocks` and in the calibration and camera loaders.
- `load_smart_h5_info` and `load_mic_h5_info` report `width`/`height` as `nx`/`ny` of the
  array the loaders return.
- No change to `max_drift_nm` since 0.1.1. Users upgrading from 0.1.0 also get the 0.1.1
  change below (#69): registered-mode values are not comparable with 0.1.0.

## [0.1.1] - 2026-10-18

### Fixed

- `driftcorrect`: `max_drift_nm` is now measured from the reference frame that
  `DriftConfig.dataset_mode` implies (#69). The step's log line, `stats.md` and per-dataset
  table use the same definition.
  - `:registered` (the default): from each dataset's own first frame, so the value no longer
    includes that dataset's registration shift, which is still reported as
    `max_intershift_nm`. In 0.1.0 a 5 µm misregistration read as 4650 nm of drift.
  - `:continuous`: from the acquisition's first frame, as in 0.1.0.
  - Registered-mode values are not comparable with 0.1.0: the inter shift is no longer
    included, and a steady drift now reads its full first-to-last size.
  - Anything that gates on `max_drift_nm` must also check `max_intershift_nm`.
  - `04_driftcorrect/stats.md` now reads `**Max drift**: <x> nm from <reference>` where
    0.1.0 read `**Max intra-dataset drift**: <x> nm`. Scripts should read
    `stepinfo(info, :driftcorrect).summary[:max_drift_nm]` rather than parse the file.

### Changed

- Requires SMLMDriftCorrection 0.2.9 (was 0.2.8). 0.2.9 fixes a registered-mode regression
  in 0.2.7 and 0.2.8 that could shift whole datasets by microns while reporting convergence.
  Registered-mode results from SMLMAnalysis 0.1.0 with SMLMDriftCorrection 0.2.8 should be
  checked (`max_intershift_nm`) or rerun.
- `DriftConfig.shift_scale` has had no effect since SMLMDriftCorrection 0.2.7. From 0.2.9 a
  non-default value logs a one-time warning; drop the setting to silence it.

## [0.1.0] - 2026-10-11

First registered release. The merged pull requests are listed in the
[v0.1.0 release notes](https://github.com/JuliaSMLM/SMLMAnalysis.jl/releases/tag/v0.1.0).

[Unreleased]: https://github.com/JuliaSMLM/SMLMAnalysis.jl/compare/v0.3.0...HEAD
[0.3.0]: https://github.com/JuliaSMLM/SMLMAnalysis.jl/compare/v0.2.0...v0.3.0
[0.2.0]: https://github.com/JuliaSMLM/SMLMAnalysis.jl/compare/v0.1.1...v0.2.0
[0.1.1]: https://github.com/JuliaSMLM/SMLMAnalysis.jl/compare/v0.1.0...v0.1.1
[0.1.0]: https://github.com/JuliaSMLM/SMLMAnalysis.jl/releases/tag/v0.1.0
