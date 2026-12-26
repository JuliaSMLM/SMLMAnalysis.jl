```@meta
CurrentModule = SMLMAnalysis
```

# Quality Filter

Single-molecule localization produces a population of fits of wildly varying
quality — bright clean blinks alongside dim, mis-fit, or multi-emitter events.
The quality-filter step keeps only the localizations that pass per-property
threshold ranges, discarding the rest. It is selected by a `FilterConfig` and is
a **native SMLMAnalysis step** (no upstream package): the thresholding logic
lives in this package.

```julia
analyze(smld, FilterConfig(psf_sigma = :single, precision = (0.0, 0.05)))   # → (filtered_smld, StepInfo)
```

## When to use / prerequisites

- Run on a `BasicSMLD` of localizations — typically right after
  [detection/fitting](@ref "Detection & Fitting") to cut weak and spurious fits
  before they reach later steps.
- The step is **repeatable** (see [The Pipeline Model](@ref)): a common pattern
  is a *coarse* filter early (e.g. a loose photon floor) and a *tighter* filter
  after [frame connection](@ref "Frame Connection"), once linked blinks have
  sharper precision.
- Filtering on `precision`, `psf_sigma`, `z`, or `sigma_z` requires emitters that
  actually carry those fields; a filter on a missing field warns and does
  nothing (`z` / `sigma_z` on 2D SMLDs, `pvalue` / `psf_sigma` after frame connection).

## Inputs, returns & artifacts

- **Input:** the current `smld`.
- **Returns:** `(filtered_smld, StepInfo)`. The filter's own
  [`FilterInfo`](@ref) (`n_before`, `n_after`, `elapsed_s`) is on `StepInfo.info`.
- **Artifacts** (when `outdir` is set, at `STANDARD` verbosity): `stats.md`
  (counts, acceptance %, criteria applied), `fit_quality.png` (photon,
  background, precision, p-value, PSF-width — and for 3D fits z and σ_z —
  distributions with the threshold/rejected regions drawn), a `fit_overlay.png`
  of sampled ROIs colored by pass/fail (drawn only when a detect-fit sample cache
  is present; gracefully skipped for a standalone filter), and a post-filter
  `localizations_per_frame.png`. At `DETAILED` verbosity a `detailed_stats.md`
  gives per-criterion pass/fail counts. A filtered SMLD is checkpointed to
  `smld_filtered.h5` at `Checkpoint.ALL`.

## Concept

Each criterion is a closed interval. An emitter is kept only if **every**
enabled criterion passes — the filters combine as a logical AND over the
population. All criteria are `(min, max)` tuples (use `-Inf` / `Inf` for an
open bound), and **every filter defaults to `nothing`, i.e. disabled**, so you
pay only for the criteria you set.

- `photons` — total fitted photons; a floor removes dim, poorly-localized blinks.
- `precision` — lateral localization precision in microns, tested as
  `max(σ_x, σ_y)`. These σ are the *exact* CRLB fit uncertainties from the MLE
  Fisher information (Smith et al. 2010; Huang et al. 2013 for sCMOS), not an
  analytical approximation. A ceiling on it bounds the resolution of the reconstruction, and removes the
  molecules at the edge of the image first (see [Precision limits and the edge of the image](@ref)).
- `pvalue` — goodness-of-fit p-value from Pearson's chi-squared statistic of the fit, the squared
  residuals over their expected variance; a floor rejects fits whose residuals are inconsistent with
  the PSF model (often multi-emitter or contaminated ROIs).
- `psf_sigma` — fitted PSF width. Real single molecules cluster tightly around
  one width; out-of-band widths flag defocus or blends. Pass an explicit
  `(min, max)` in microns, `:auto` to bound the population **mode ± 10 %**
  (computed per axis for anisotropic `σx`/`σy` models), or `:single` to drop the fits
  that hold two molecules (see [Two molecules fitted as one](@ref)). One number is the width of a
  single molecule, for the same rule.
- `z`, `sigma_z` — axial position and axial precision (microns) for 3D fits;
  the axial analogs of `photons`-window and `precision`. The `z` window keeps the depths
  where the PSF is calibrated. Fits that end at a limit of z are removed by detection already.

When emitters have no p-value (for example, frame-connected, BaGoL, or loaded
`Emitter2DFit`/`Emitter3DFit` output), `pvalue` warns and has no effect. Other
criteria still apply, and diagnostics omit the p-value panel and overlay label.

## Configuration

All fields are `(min, max)` tuples (microns where a length), `nothing` to
disable; `psf_sigma` also accepts the symbols `:auto` and `:single`, or one width.

| field | typical | meaning |
|---|---|---|
| `photons` | `nothing` | photon-count window. A floor removes dim molecules, which the [Detection threshold](@ref) should decide on; an upper limit removes [beads](@ref "Beads") |
| `precision` | `(0.0, 0.05)` | lateral precision `max(σ_x, σ_y)` window, µm. 50 nm drops failed fits only; a lower limit also drops molecules. Read [Precision limits and the edge of the image](@ref) first |
| `pvalue` | `nothing` | goodness-of-fit p-value window. A floor such as `(1e-3, 1.0)` rejects bad fits, and in crowded movies many good ones; see [Two molecules fitted as one](@ref) |
| `psf_sigma` | `:single` | widths up to that of a single molecule, with room for the error of each fit; or a window in µm; or `:auto`, mode ± 10 %, which drops half of the single molecules below 300 photons |
| `z` | `(-0.4, 0.4)` | axial-position window, µm (3D only; no-op on 2D) |
| `sigma_z` | `(0.0, 0.030)` | axial-precision window, µm (3D only; no-op on 2D) |

See the [API Reference](@ref) for the complete field list.

```julia
# Right after detection: p-value and PSF width exist only on single fits
(smld, info) = analyze(smld, FilterConfig(psf_sigma = :single, precision = (0.0, 0.05)))

info.info.n_after / info.info.n_before    # acceptance fraction
```

## Output & interpretation

`StepInfo.summary` reports the headline numbers:

| field | meaning |
|---|---|
| `n_before` | localizations entering the filter |
| `n_after` | localizations kept |
| `acceptance` | `n_after / n_before`, rounded to 3 digits |

Sanity checks: inspect `fit_quality.png` and confirm the threshold lines sit on
the *shoulders* of each distribution, not through its peak — a filter that
removes most of the data is usually mis-set (e.g. a precision ceiling tighter
than the fits can achieve, or a photon floor above the median). The per-criterion `detailed_stats.md` (DETAILED
verbosity) shows which single criterion is responsible for most of the loss.

## Precision limits and the edge of the image

**Always drop failed fits,** with `precision = (0.0, 0.05)`. Up to 0.2 % of the fits in simulated movies reported an uncertainty above 50 nm, the largest 0.2 µm; `psf_sigma = :single` keeps them, because their width is
uncertain too. One such fit can join the tracks of several molecules, and [Bayesian grouping](@ref "Bayesian Grouping (BaGoL)") can run out of memory on it. In simulated movies at backgrounds of 5 to 60 photons per pixel
no more than 0.15 % of the molecules had an uncertainty above 50 nm, most of them within 0.1 µm of the edge.

A much lower limit removes good fits of single molecules: the dim ones everywhere, and at the edge of the image also bright ones. Only part of the light of a molecule at the edge
falls on the image, so the fit knows its position across the edge less well, and says so. In simulated movies fitted with GaussMLE 0.4.2, with a PSF width of 0.13 µm and 1800 detected photons per molecule:

| Distance from the edge | 0.3 µm | 0.2 µm | 0.15 µm | 0.1 µm | 0.05 µm | 0.025 µm |
|---|---|---|---|---|---|---|
| Reported precision across the edge, times that in the middle | 1.0 | 1.2 | 1.4 | 1.7 | 2.3 | 2.7 |
| Shift of the fitted positions into the image | 0 nm | 0 nm | 0 nm | 1 nm | 4 nm | 7 nm |

With `precision = (0.0, 0.007)` these molecules, 3.8 nm in the middle, are lost within 0.08 µm of the edge. Of molecules with 720 photons a quarter is lost in the middle, and all within 0.2 µm of the edge.

- **To count molecules, or measure their density,** set no lower limit on `precision`, and none on `photons`; set the [Detection threshold](@ref) right.
- **To measure distances between neighbors,** leave out the outermost 0.1 µm by position, which treats all brightnesses alike and takes the shifted positions out:

```julia
(x1, x2), (y1, y2) = extrema(smld.camera.pixel_edges_x), extrema(smld.camera.pixel_edges_y)      # the image in µm; a crop does not start at 0
inside(e) = x1 + 0.1 < e.x < x2 - 0.1 && y1 + 0.1 < e.y < y2 - 0.1
smld = SMLMAnalysis.BasicSMLD(filter(inside, smld.emitters), smld.camera, smld.n_frames, smld.n_datasets, smld.metadata)
```

- **For a picture** a limit does little harm. Choose it from the precision histogram in `fit_quality.png`, at three times its peak or more.

## Beads

A bead used as a marker is on in every frame, and later steps would take it for a structure. Drop it right after detection, in a filter of its own: the width and the intensity filter
measure what a single molecule looks like on all fits they get, and a bead has one in every frame.

- **A bead brighter than the molecules:** an upper limit on `photons` above the brightest molecules in `fit_quality.png`, such as `FilterConfig(photons = (0.0, 50_000.0))`.
- **A bead as bright as a molecule:** an upper limit on the length of a track in [frame connection](@ref "Frame Connection"), `FrameConnectConfig(track_length = (1.0, 50.0))`. This does not remove bright beads: they
  move by more than their small reported error from frame to frame and come out as many short tracks.
- **Any bead whose place you know:**

```julia
away(e) = hypot(e.x - 3.2, e.y - 9.0) > 0.5                          # a bead at (3.2, 9.0) µm
smld = SMLMAnalysis.BasicSMLD(filter(away, smld.emitters), smld.camera, smld.n_frames, smld.n_datasets, smld.metadata)
```

## Two molecules fitted as one

Two molecules that emit in the same frame less than about three PSF widths apart are often
fitted as one spot between them. The fit is bright and reports a small uncertainty, so neither
`photons` nor `precision` removes it, and later steps take it for a molecule of its own. The
detection report states how crowded a movie is (see [Detection and fitting](detectfit.md)).

The fitted width shows them. `psf_sigma = :single` keeps a fit when

```math
\frac{\sigma}{\sigma_0} - 1 \le 3 \sqrt{\left(\frac{\epsilon}{\sigma}\right)^2 + \left(\frac{s}{\sigma_0}\right)^2}
```

where ``\sigma_0`` is the usual width of a single molecule, ``\epsilon`` the width error the fit
reports, and ``s`` the spread of the widths beyond their errors. In words: a width may lie above the usual one by
three times its own error, both in percent. The error in microns grows with the width, so with it a wide spot would excuse
itself. In percent it stays about the same among fits of single molecules with a PSF of 1 to 1.3 pixels, and grows a little with
wider ones; the rule then spares good fits and keeps a few more fused ones.

``\sigma_0`` is the most common width among the fits whose width is known to 20 % and lies within 1.5
times the `psf_sigma` that detection was set to (`BoxerConfig`). It is measured on each dataset, since
the focus can differ. The range leaves out bright single pixels and most fits on the edge of the
illuminated area. ``s`` is measured on the narrow side of ``\sigma_0`` and is at least 2 % of it, which keeps
molecules up to about 200 nm out of focus. `stats.md` lists both.

```julia
(smld, _) = analyze(smld, FilterConfig(psf_sigma = :single))

# with the width of a single molecule given, in microns
(smld, _) = analyze(smld, FilterConfig(psf_sigma = 0.13))
```

A given width is used as it is. It is needed for localizations that do not carry the detection setting,
such as those from a file of an earlier version; `:single` then stops with an error that says so.

**What it does.** In simulated movies with 1,000 photons per molecule on average and a background of 10
photons per pixel, it removes about 70 % of the fused fits and at most 2 % of the fits of one molecule, at
0.03 to 0.3 active molecules per µm² per frame. At 1 molecule it removes about 60 %. A cut at
`pvalue = (1e-3, 1.0)` removes 60 to 90 %, but takes 2 % of the good fits at 0.03 molecules per
µm² per frame, 6 % at 0.1, 17 % at 0.3 and 47 % at 1, because light from a neighbor at the edge of the box lowers the p-value of
a good fit. It also removes bright single molecules whenever the real PSF is not the model's.

**What it misses.** Two molecules closer than about 150 nm at 1,000 photons look like one. A wide PSF or
a high background hides more pairs: with a PSF of 1.7 pixels and a background of 25 to 80 photons per pixel
it removes 63 to 82 % of the fused fits when all molecules have 1,000 photons and 40 to 58 % when their
brightness varies, with at most 1.1 % of the good fits. Over a background of 120 that falls to 52 to 55 % and
about 30 %. Above 1 bright molecule per µm² per frame, neighbors
change nearly every width, and it removes about half. It finds little where most fits are fused, because these then
set the usual width: in dense clusters, with 2 or more molecules on at a time within 100 nm, and from 3 bright molecules
per µm² per frame. A usual width in `stats.md` well above the detection setting is the sign.
The [intensity filter](intensityfilter.md) after it finds many of the pairs that lie on top of each other.

**What it costs.** Of molecules with only 200 photons it takes 1 to 2 % of the good fits over a background of 10
photons per pixel and 2 to 5 % over 50, because the scatter of a width with a large error is skewed to wide spots; over
50 it also misses half of the fused fits or more, and the usual width comes out 4 to 9 % too small (up to 24 % with a PSF of 1.7 pixels), which the
detection report says. A higher [Detection threshold](@ref) keeps dim molecules out instead. Over a
background of 60 to 150 photons per pixel it takes up to 3 % of the good fits of molecules with 800 to 1,200 photons, about 1 % on average. With `GaussianXYNBSXSY`, which fits a
width along each axis, it takes 3 to 6 % of all good fits at 0.3 molecules per µm² per frame, most of them stretched along one axis by the light of a neighbor.
When molecules lie at different depths it takes those far out of focus, whose spots really are wider: up to
1 % of the good fits over ±200 nm, 3 to 11 % over ±300 nm, and 13 to 22 % over ±400 nm, the more the brighter
they are. The loss can fall on one stretch of time, when the focus is lost during a movie, or on one corner
of the image, when the field is curved; a loss in one corner gives no warning.

**Warnings.** The filter warns when

- the width of a single molecule was not found in a dataset: fewer than 20 fits have a precise width in the
  range, or the most common one lies at its end. Either `BoxerConfig(psf_sigma)` is wrong, or most fits are not
  single molecules in focus. Every fit of that dataset is kept, also when a fit with a width along x and one along y
  lacks only one of them;
- a width given as a number is more than 1.5 times away from the detection setting, such as `130` for `0.13`;
- it drops more than a quarter of a dataset, or of the fits in a tenth of its frames. The movie is then very
  crowded, shows a bright edge or lost its focus, or the width is wrong. The message gives the width that was
  used. Look at `fit_quality.png` before going on.

The warnings also stand in the filter's `stats.md`.

**Hot pixels.** A pixel that is bright in every frame is detected in every frame. The fit of a single one ends at the smallest width it may have, and detection removes it: `stats.md` counts these
among the fits without a finite result, and the log warns when they are more than 1 % of all. Two hot pixels in the same box are fitted as one spot, which stays and can shift the usual
width without a warning. The sign is many fits at the same places in every frame. Mark such pixels as dead in the camera, and detection and fits leave them out:

```julia
gain = fill(0.46, ny, nx)                      # electrons per count, one value for each pixel
gain[row, column] = 0                          # for each hot pixel
camera = SCMOSCamera(nx, ny, 0.1, 1.6; offset = 100.0, gain)
```

In a simulated movie with 25 hot pixels and 3 molecules per frame, `psf_sigma = :single` then left 889 good fits and 1 other. Without the marks it left 665 good ones and 1,005 others,
and the usual width came out 6 % too small. Few hot pixels rarely do that much: of 120 simulated movies with 3 or 10 of them, 4 lost more than 20 % of the good fits.

Two kinds of molecule with different widths are not told apart: the more common one sets the width, and the
wider one is dropped if it is the rarer. Beads and other spots that are on in every frame count in every frame, so a
few of them can set the width in a sparse movie, and the molecules are then dropped if they are wider.

It needs a model with a free width, such as `GaussianXYNBS`, and it belongs before frame connection, which
does not keep the widths. Otherwise it warns and keeps every fit.

## Notes & caveats

- **Order matters for downstream precision.** Filtering on `precision`
  before frame connection uses single-blink CRLB values; the same
  filter after connection acts on the combined, higher-precision tracks. Decide
  which population you mean to threshold.
- **`:auto` follows the data.** The mode ± 10 % band adapts to the fitted-width
  distribution of the whole `smld`, one band for all its datasets, so the *same* `FilterConfig(psf_sigma = :auto)`
  yields different bounds on different acquisitions — a feature for batch runs,
  but check the bounds drawn in `fit_quality.png` if a dataset is unusual.
- **3D filters do nothing on 2D.** `z` / `sigma_z` are skipped, with a warning, when
  emitters lack those fields, so leaving them set in a shared config is harmless.
- **Disabled by default.** An empty `FilterConfig()` passes everything through
  unchanged.

## References

- C. S. Smith, N. Joseph, B. Rieger, K. A. Lidke. "Fast, single-molecule
  localization that achieves theoretically minimum uncertainty." *Nature Methods*
  **7**, 373–375 (2010).
  [doi:10.1038/nmeth.1449](https://doi.org/10.1038/nmeth.1449) — the exact CRLB
  (from the MLE Fisher information) behind the `σ` values the `precision` criterion
  bounds.
- F. Huang, T. M. P. Hartwich, F. E. Rivera-Molina, *et al.* "Video-rate nanoscopy
  using sCMOS camera-specific single-molecule localization algorithms." *Nature
  Methods* **10**, 653–658 (2013).
  [doi:10.1038/nmeth.2488](https://doi.org/10.1038/nmeth.2488) — extends the exact
  CRLB to per-pixel sCMOS noise.
- F. Huang, S. L. Schwartz, J. M. Byars, K. A. Lidke. "Simultaneous
  multiple-emitter fitting for single molecule super-resolution imaging."
  *Biomedical Optics Express* **2**, 1377–1393 (2011).
  [doi:10.1364/BOE.2.001377](https://doi.org/10.1364/BOE.2.001377) — rejecting fits by a
  goodness-of-fit test, there with a log-likelihood ratio.

This is a native SMLMAnalysis step; see the [API Reference](@ref) for the full
`FilterConfig` field list.
