```@meta
CurrentModule = SMLMAnalysis
```

# Intensity Filter

When two fluorophores are active at once inside a single diffraction-limited
spot, the fitter sees one blob and returns a single localization with a corrupted
position and an abnormally **high photon count**. The intensity filter rejects
these multi-emitter events with a statistical test on brightness. It is a step
**native to SMLMAnalysis**, selected by an `IntensityFilterConfig`.

```julia
analyze(smld, IntensityFilterConfig(cutoff = 0.01))   # → (filtered_smld, StepInfo)
```

## When to use / prerequisites

- Run on a fitted `BasicSMLD` whose emitters carry `photons` (i.e. after
  [Detection & Fitting](@ref "Detection & Fitting")).
- Most valuable on **denser data**, where simultaneous activations within one PSF
  are common (e.g. high-density dSTORM/PAINT). On very sparse data it has little
  to reject.
- It needs enough localizations to estimate the excitation field — see
  `min_bin_count` below.

## Inputs, returns & artifacts

- **Input** — the current `smld`.
- **Returns** — `(filtered_smld, StepInfo)`; the `StepInfo.info` is an
  `IntensityFilterInfo`.
- **Artifacts** (when `outdir` is set) — diagnostic figures of the fitted
  excitation field and the per-localization p-value distribution, plus the usual
  `config.toml` / `info.toml`.

## Concept

A molecule that is lit during a whole frame gives a Poisson number of photons, whose mean varies
across the field of view with the excitation intensity. A count far above that mean is not one
molecule. The filter needs the mean, and takes it from the data:

1. **Estimate the expected single-emitter rate, spatially.** The field of view is
   binned (`n_bins` per axis); in each bin the `rate_percentile` (default 95th)
   of the photon distribution is taken as the brightness of one fully lit molecule
   there: above frames in which a molecule was lit only in part, and below doubles as long as these
   are fewer than 5 %. A smooth field model is then fit across bins: a
   spatially-varying Gaussian beam (`field_mode = :gaussian`) or a single global
   rate (`:uniform`).
2. **Test each localization.** Given its position's expected rate λ, a
   **Poisson upper-tail test** asks how improbable the observed photon count is
   under single-emitter emission. Localizations with p-value below `cutoff` are
   rejected as multi-emitter events.

### What it removes

Shares of the doubles removed, and of the single molecules lost, in simulated photon counts with
1,800 photons per molecule and frame (mean of six runs of 20,000 localizations). "Blinking" molecules are on for 2.5 frames on average, so
many frames are lit only in part. "Unequal" molecules differ in brightness by 30 % (standard deviation).

| true share of doubles | 1 % | 3 % | 10 % | 20 % | singles lost with no doubles |
|---|---|---|---|---|---|
| always lit, equal | 100 % | 100 % | 1 % | 0 % | 0 % |
| blinking, equal | 89 % | 89 % | 45 % | 2 % | 0 % |
| always lit, unequal | 82 % | 77 % | 42 % | 19 % | 3 % |
| blinking, unequal | 55 % | 53 % | 38 % | 21 % | 3 % |
| blinking, equal, `rate_percentile = 0.85` | 89 % | 90 % | 89 % | 70 % | 0 % |
| blinking, unequal, `rate_percentile = 0.85` | 71 % | 70 % | 65 % | 55 % | 11 % |

So the filter works while fewer than `1 - rate_percentile` of the localizations are doubles; above, the
percentile lies among the doubles, and most pass. Where more are expected, choose a lower
`rate_percentile`. The detection report gives the density of active molecules. For molecules spread at random, blinking and of 1,800 photons, about 3 % of
the fits have a second molecule within 0.25 µm where the report says 0.1 per µm² per frame, 9 % where it says 0.25, and 29 % where it says 0.55 (the report is low in
crowded movies, since a fused fit counts as none); in clusters it is more. See "How crowded is too crowded" in [Detection & Fitting](@ref "Detection & Fitting").

### Use the width first

Put `FilterConfig(psf_sigma = :single)`, which drops fits wider than one molecule (see [Two molecules fitted as one](@ref)), before this
filter. The two find different pairs: the width finds those that lie apart, this filter those that lie on top of each other. What the width removes also no longer
raises the percentile. The width needs a fit with a free width, such as `GaussianXYNBS`; without one that filter warns and keeps everything.

For clustered samples, and for crowded movies, where the detection report gives more than about 0.4 active molecules per µm² per frame, lower the percentile too:

```julia
(smld, _) = analyze(smld, FilterConfig(psf_sigma = :single))
(smld, _) = analyze(smld, IntensityFilterConfig(rate_percentile = 0.85))
```

Keep the default, 0.95, for molecules that are sparse and evenly spread, above all when their brightness varies.

Shares of the fits of two or more molecules removed in simulated movies of blinking molecules, detected and fitted, at 0.3 and at 1 active molecules per µm² per frame (clusters: 0.3 and 0.8). These are the true densities; the detection report says 0.25 and 0.55, or 0.15 and 0.4 when the brightness varies.
In brackets the isolated single molecules lost at 0.3.

| | this filter alone | width alone | width, then this filter | the same with 0.85 |
|---|---|---|---|---|
| equal molecules, even light | 24, 9 % (0) | 81, 63 % (0.2) | 92, 70 % (0.2) | 93, 84 % (1) |
| clusters of 8 molecules, 80 nm wide | 14, 10 % (0) | 47, 53 % (0.1) | 61, 59 % (0.1) | 88, 76 % (0.1) |
| molecules that differ in brightness by 30 % | 25, 9 % (0.1) | 78, 57 % (0.1) | 84, 64 % (3.3) | 87, 75 % (11) |

A lower percentile costs single molecules where brightness varies and the movie is not crowded, as the last row shows.

### The estimate of the share of doubles

Optionally (`estimate_p2`), the filter also estimates **p₂**, the fraction of localizations that are
really two overlapping emitters. It does not change what is filtered. The default
`p2_method = :mixture` fits the field-normalized photon distribution as a
two-component mixture, ``h = (1-p)\,f_\text{single} + p\,f_\text{double}`` with
``f_\text{double} = f_\text{single} \ast f_\text{single}`` and a Gamma distribution for ``f_\text{single}``.

Photon counts alone do not determine ``p``: any distribution of counts could be that of single
molecules. The estimate is therefore as good as the Gamma model. Blinking molecules do not follow
it, and the fit then gives a share near zero whatever the true one is. So the filter measures how well the
model describes the counts (`p2_misfit`, about 1 when it does) and gives **no estimate** when that is above 1.5,
when molecules differ in brightness by more than about 45 %, since a bright one then looks like two, or by less than about 7 %, which the model does not cover, or with fewer than 5000 localizations. Expect none for most movies. A missing estimate says nothing about
how many doubles there are, and is no reason to leave the filter out.

The legacy `:tail` method takes the ratio of bright-tail mass above
`p2_tail_threshold` and is biased high (it attributes the whole single-emitter
tail to doubles); it is kept for comparison.

## Configuration

| field | default | meaning |
|---|---|---|
| `cutoff` | `0.01` | p-value cutoff; localizations with p < cutoff are rejected |
| `field_mode` | `:gaussian` | excitation-field model: `:gaussian` (spatially-varying beam) or `:uniform` (one global rate) |
| `n_bins` | `10` | spatial grid bins per axis for field estimation |
| `min_bin_count` | `30` | minimum localizations per bin to estimate its rate |
| `rate_percentile` | `0.95` | per-bin percentile taken as the single-emitter rate; higher = more permissive. Below one minus the share of doubles expected |
| `estimate_p2` | `true` | also estimate the double-emitter fraction p₂ (info only) |
| `p2_method` | `:mixture` | p₂ estimator: `:mixture` (mixture fit, given only when its model describes the counts; default) or `:tail` (legacy tail ratio, biased high) |
| `p2_tail_threshold`, `p2_n_bins` | `1.0`, `200` | tail threshold τ (units of λ) for `:tail` and the tail diagnostics; histogram bins of the mixture fit |

```julia
(filtered, info) = analyze(smld,
    IntensityFilterConfig(cutoff = 0.01, field_mode = :gaussian, rate_percentile = 0.95))

info.info.p2_estimate    # estimated double-emitter fraction (or nothing)
```

## Output & interpretation

`IntensityFilterInfo` reports:

| field | meaning |
|---|---|
| `n_before`, `n_after` | localizations in and surviving |
| `field_mode` | the field model actually used |
| `lambda_max_global` | photon count at `rate_percentile` over all localizations; not the peak of the fitted field, which is `A + bg` in `IntensityFilterInfo.field_params`. `0` when the filter was skipped (fewer than 100 localizations) |
| `field_fit_r2` | goodness of the field fit |
| `p2_estimate` | estimated fraction of double-emitter events, or `nothing` when the counts do not support an estimate |
| `p2_misfit` | misfit of the model behind the estimate, about 1 when it describes the counts |
| `p2_tail_obs`, `p2_tail_f2` | share of the localizations at or above the tail threshold, and of the sums of two of them |

Sanity checks: `field_fit_r2` should be high for a clean `:gaussian` fit — if it
is poor, the beam assumption may not hold and `:uniform` is the safer choice. When molecules are unequally
bright, the filter removes up to `1 - rate_percentile` of them even where there are no doubles, so a rejected
share of a few percent is no sign of doubles by itself. The filter warns when the estimate, where there is one, exceeds
`1 - rate_percentile`.

## Notes & caveats

- **Native, in-house method** — the per-bin-percentile + smooth-field +
  Poisson-tail approach is implemented in SMLMAnalysis; there is no separate
  upstream package for it.
- **Field estimation needs data.** With too few localizations per bin (below
  `min_bin_count`) the field estimate is unreliable; reduce `n_bins` or fall back
  to `field_mode = :uniform`.
- **Repeatable.** Like the other filters, it can appear more than once in a
  pipeline, though once is typical.

## References

This is a method native to SMLMAnalysis; there is no separate primary
publication. See the [API Reference](@ref) for the full `IntensityFilterConfig`
and `IntensityFilterInfo` field lists.
