```@meta
CurrentModule = SMLMAnalysis
```

# Drift Correction

Sample drift — the slow wander of the stage during a long acquisition — blurs a
super-resolution reconstruction just as motion blur smears a photograph. The
drift-correction step estimates the drift trajectory and subtracts it from every
localization. It is selected by a `DriftConfig` and backed by
[SMLMDriftCorrection](https://github.com/JuliaSMLM/SMLMDriftCorrection.jl), which
corrects drift **fiducial-free** — no beads required.

```julia
analyze(smld, DriftConfig(degree = 3, dataset_mode = :continuous, chunk_frames = 2500))   # → (corrected_smld, StepInfo)
```

## When to use / prerequisites

- Run on a `BasicSMLD` of localizations (after [detection/fitting](@ref
  "Detection & Fitting"), and usually after a [quality filter](@ref
  "Quality Filter") and [frame connection](@ref "Frame Connection")).
- Drift is estimated from the data's own redundancy — the same fixed structures
  reappear across frames — so it needs enough localizations spread over the
  acquisition to register against. Very sparse data drifts-correct poorly.

## Inputs, returns & artifacts

- **Input:** the current `smld`.
- **Returns:** `(corrected_smld, StepInfo)`. The fitted drift model is on
  `StepInfo.info.model`, and the pipeline also surfaces it on
  [`AnalysisResult`](@ref)`.drift_model`.
- **Artifacts** (when `outdir` is set): `drift_trajectory.png` (X/Y drift vs.
  frame and the XY path), `stats.md` (max drift, inter-dataset shifts, entropy,
  convergence), and at `DETAILED` verbosity a `per_dataset.md` breakdown. A
  corrected SMLD is checkpointed to `smld_corrected.h5` at `Checkpoint.EXPENSIVE`.

## Concept

The algorithm models the reconstruction as a Gaussian mixture and searches for
the drift trajectory that makes the localizations of fixed structures pile up as
tightly as possible — i.e. the trajectory that **minimizes the entropy** of the
rendered cloud (Cnossen et al. 2021). The trajectory itself is expanded in a
**Legendre-polynomial** basis over normalized time, so `degree` sets how
wiggly a drift path the fit can follow. This refines the fiducial-free,
redundancy-based approach of Wester et al. 2021. For the full derivation see the
SMLMDriftCorrection documentation.

## Two modes

`dataset_mode` chooses how the datasets within an SMLD relate (see
[Multi-Dataset](@ref "Multi-Dataset Acquisitions")):

- **`:continuous`** — one long, uninterrupted movie. Split a long acquisition
  into chunks (`chunk_frames`), see [Choosing degree and chunks](@ref).

  ```julia
  DriftConfig(degree = 3, dataset_mode = :continuous, chunk_frames = 2500)
  ```

- **`:registered`** — multiple independent acquisitions of the same field of view
  with stage registration between them (e.g. SeqSRM). Each dataset is corrected
  independently and then aligned to the others; this requires spatial overlap
  between datasets.

  ```julia
  DriftConfig(degree = 2, dataset_mode = :registered)
  ```

## Configuration

`DriftConfig` is re-exported from SMLMDriftCorrection (the "upstream owns the
config" idiom). The fields you set most often:

| field | typical | meaning |
|---|---|---|
| `degree` | `2`–`5` | polynomial degree of the drift trajectory; higher = more flexible |
| `dataset_mode` | `:registered` | `:continuous` (one movie) or `:registered` (independent, overlapping acquisitions) |
| `quality` | `:singlepass` | `:singlepass` (fast) or `:iterative` (refines to convergence) |
| `chunk_frames` | `0` | for continuous mode, frames per chunk; `0` = one polynomial over the whole movie |
| `n_chunks` | `0` | alternative to `chunk_frames`: fixed number of chunks |
| `auto_roi` | `false` | estimate drift from a dense ROI subset (faster, stronger signal) |

See the SMLMDriftCorrection documentation for the complete field list and
defaults.

```julia
# One movie of 10,000 frames, in 4 chunks
(corrected, info) = analyze(smld,
    DriftConfig(degree = 3, dataset_mode = :continuous, chunk_frames = 2500))

drift = info.info.model                       # the fitted drift model
SMLMAnalysis.SMLMDriftCorrection.drift_trajectory(drift)   # sampled trajectory (µm)
```

## Choosing degree and chunks

For one long movie of unknown drift, connect frames first (2D only, see below), then start with

```julia
DriftConfig(degree = 3, dataset_mode = :continuous, chunk_frames = 2500)
```

if that leaves at least 500 localizations in every chunk; the last one of a movie that bleaches has the fewest. `chunk_frames` is rounded, so that all chunks have the same length. In eight simulated movies of 10,000 frames, with 2,100 to 6,800 localizations, it left 0.3 to
1.6 nm (rms) of a straight drift, of waves, and where there was no drift. Of random walks it left 14 to 16 nm, and no setting tried left less than 11.

- **One polynomial of degree 2 over a long movie is too stiff.** In a simulated movie of 10,000 frames it left 24 nm in x and 30 nm in y. `converged` was `true`, as it always is
  with `quality = :singlepass`: it does not say that the drift is gone.
- **With 300 to 2,000 localizations, use no chunks,** and one polynomial of degree 5 over the whole movie: `DriftConfig(degree = 5, dataset_mode = :continuous)`. In simulated movies of 10,000 frames
  with 300 to 600 localizations it left 2 to 3 nm (median) of a drift that is straight or turns a few times, where degree 3 left up to 10 nm and degree 1 up to 35 nm; the worst movie was 18 nm off. Of waves it left 20 nm, and 118 nm in the worst movie. Chunks of 2,500 frames
  ended more than 100 nm off in 14 of 18 fits with 600 to 1,000 localizations. For a drift known to be straight take degree 1.
- **With fewer than 300 localizations** the drift cannot be measured from them.
- **3D localizations** cannot go through frame connection, so correct the single fits. Chunks need much memory on a wide field: about 10 to 16 GB for a field 15 µm wide and
  0.6 µm deep, 70 to 80 GB for one 49 µm wide, however few the localizations are. Without that memory use one polynomial over the whole movie.

**Trying several settings.** With at least 2,000 localizations after frame connection, the setting with the lowest `entropy` is within 1 nm of the best one you try, among degrees up to 12 on the
whole movie and chunks of at least 500 localizations. With fewer, the entropy favors settings that follow noise: do not choose by it. Compare runs on the same localizations with the same `maxn` only.

These numbers are from simulated movies, corrected with development versions of SMLMDriftCorrection 0.2.11; those for degree 5 with a prototype of its fit.

## Output & interpretation

The step's `StepInfo.summary` reports the headline numbers:

| field | meaning |
|---|---|
| `max_drift_nm` | largest drift excursion (nm); see below |
| `max_intershift_nm` | largest shift between datasets, or between chunks when a dataset is split (nm) |
| `dataset_mode`, `quality` | the mode/quality actually used |
| `converged`, `iterations` | for `:iterative` quality |
| `entropy`, `backend` | final entropy, and compute backend. For comparing settings with it see [Choosing degree and chunks](@ref) |

`max_drift_nm` is measured from a reference frame that depends on `dataset_mode`.
In `:continuous` it is the acquisition's first frame, so the shifts between chunks
are accumulated drift and count toward it. In `:registered` it is each dataset's
own first frame. There an inter shift is a registration offset between independent
acquisitions, so it is excluded from `max_drift_nm` and reported as
`max_intershift_nm`.

Sanity checks: a sensible `max_drift_nm` is tens to a few hundred nm over a long
acquisition; the `drift_trajectory.png` should look like a smooth wander, not
noise. The step **warns** (at `PROGRESS`) when these shifts exceed
~500 nm. Between chunks they are accumulated drift, or a chunk with few localizations that was laid on the wrong structure; between datasets it is usually a sign the wrong `dataset_mode` was chosen (e.g.
`:registered` on data acquired as one continuous movie).

The correction also compares stretches of the corrected data with all the rest. It warns when one lies beside the rest, because the polynomial does not follow the drift or the stage jumped, and when
the data cannot tell, for example with fewer than 200 localizations in a dataset or chunk. It finds many wrong corrections, not all.

In `:registered` another warning names datasets that "bring no more of their sites within 30 nm of the other datasets than chance does".
Nothing in the data then shows that their shifts are right, and they can be micrometers off: their molecules hardly return in the other datasets,
or the stage was somewhere else. Three or more beads that are seen in every dataset are enough to align them.

## Notes & caveats

- **Mode mismatch is the most common mistake.** Continuous data corrected as
  `:registered` (or vice versa) produces large spurious inter-dataset shifts;
  heed the warning and switch modes.
- **Frame numbering is per-dataset**, which is what lets the Legendre basis
  normalize each dataset's time to ``[-1, 1]`` — see
  [Multi-Dataset](@ref "Multi-Dataset Acquisitions").
- **Threads help.** Per-dataset correction is parallelized; start Julia with
  `-t auto`.

## References

- J. Cnossen, T. J. Cui, C. Joo, C. Smith. "Drift correction in localization
  microscopy using entropy minimization." *Optics Express* **29**, 27961 (2021).
  [doi:10.1364/OE.426620](https://doi.org/10.1364/OE.426620)
- M. J. Wester, *et al.* "Robust, fiducial-free drift correction for
  super-resolution imaging." *Scientific Reports* **11**, 23672 (2021).
  [doi:10.1038/s41598-021-02850-7](https://doi.org/10.1038/s41598-021-02850-7)

See the [SMLMDriftCorrection documentation](https://github.com/JuliaSMLM/SMLMDriftCorrection.jl)
for the algorithm in full and all configuration options.
