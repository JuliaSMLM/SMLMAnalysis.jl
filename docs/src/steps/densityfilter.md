```@meta
CurrentModule = SMLMAnalysis
```

# Density Filter

Isolated localizations — single fits with no nearby support — are usually noise:
spurious detections, mis-fits, or unlabeled background. The density filter drops
them by counting each localization's neighbors and rejecting those with too few.
It is selected by a `DensityFilterConfig` and is a **native** SMLMAnalysis step
(built on a KD-tree from
[NearestNeighbors.jl](https://github.com/KristofferC/NearestNeighbors.jl)); no
upstream package backs it.

```julia
analyze(smld, DensityFilterConfig())   # → (filtered_smld, StepInfo)
```

## When to use / prerequisites

- Run on a `BasicSMLD` of localizations, typically **late** in the pipeline —
  after [drift correction](@ref "Drift Correction") and
  [frame connection](@ref "Frame Connection"). Those steps sharpen and
  consolidate localizations, so the neighbor counts reflect true structure rather
  than blur or repeated blinks.
- It needs molecules that are localized more than once, or that lie in clusters. Evenly
  spread molecules seen once look the same as false localizations; leave the step out for them,
  and to count molecules, since it drops molecules seen once.

## Inputs, returns & artifacts

- **Input:** the current `smld`.
- **Returns:** `(filtered_smld, StepInfo)`. The per-step
  [`DensityFilterInfo`](@ref) is on `StepInfo.info`.
- **Artifacts** (when `outdir` is set): `stats.md` (input/output/rejected counts
  and the chosen threshold) and `neighbor_histogram.png` (the neighbor-count
  distribution with the threshold marked) at `STANDARD` verbosity, plus the saved
  config and info. A filtered SMLD is checkpointed to `smld_density.h5` at
  `Checkpoint.ALL`.

## Concept

For every localization the step counts how many other localizations lie within
`n_sigma` *combined localization uncertainties*. The neighbor test is per-pair
and precision-aware: localizations ``i`` and ``j`` are neighbors when their
center-to-center distance satisfies

```math
d_{ij} < \texttt{n\_sigma} \cdot \sqrt{\sigma_i^2 + \sigma_j^2},
```

where each ``\sigma = \sqrt{\sigma_x^2 + \sigma_y^2}`` is the radial CRLB
uncertainty (µm). Because the radius scales with each pair's own precision, dense
high-precision regions (small ``\sigma``) require closer neighbors to count,
while loosely localized points get a proportionally larger search radius. A 2-D
KD-tree over the ``(x, y)`` coordinates (µm) does a coarse range query
(`n_sigma` times the largest combined uncertainty), then the exact per-pair test refines each candidate.

The threshold is a minimum neighbor count. With `min_neighbors = :auto` the step finds it from chance. A false
localization falls on a random place, so it has as many neighbors as a random place has. The step counts the
neighbors at 20,000 places spread evenly over the camera's field, and compares. With ``P(k)`` the share with fewer
than ``k`` neighbors, among the localizations and at the random places, the share of false localizations is at most

```math
f = \min_k \frac{P_\text{data}(k)}{P_\text{random}(k)},
```

and a threshold ``k`` removes ``P_\text{data}(k) - f\,P_\text{random}(k)`` that they do not explain. The step takes
the largest threshold for which that is at most 1 % of the data. When ``f`` is above 80 %, it warns and keeps everything.

In simulations of evenly spread and of clustered molecules, each localized 10 times on average, with up to 30 % false localizations and up to
30 molecules per µm², it removed 1 to 2 % of the molecules' localizations and 69 to 99 % of the false ones. Where molecules and false localizations
filled only a quarter of the field, it removed 41 to 99 % of the false ones. At 300 molecules per µm² false localizations have neighbors too, and it removed a quarter of them.
Molecules localized only once cannot be told from false ones: when molecules were localized 3 times on average, 2 to 9 % of their localizations were removed.

## Configuration

| field | typical/default | meaning |
|---|---|---|
| `n_sigma` | `2.0` | neighbor radius in combined-uncertainty units; ``j`` counts as a neighbor of ``i`` when ``d_{ij} < \texttt{n\_sigma}\sqrt{\sigma_i^2+\sigma_j^2}`` |
| `min_neighbors` | `:auto` | minimum neighbor count to keep a localization; `:auto` finds it from the neighbors at random places, or pass an `Int` |

See the [API Reference](@ref) for the complete field list.

```julia
# Automatic threshold
(filtered, info) = analyze(smld, DensityFilterConfig())

# Keep only localizations with ≥ 2 neighbors within 3σ
(filtered, info) = analyze(smld, DensityFilterConfig(n_sigma = 3.0, min_neighbors = 2))

info.info.threshold   # the neighbor-count threshold actually applied
```

## Output & interpretation

`StepInfo.summary` reports the headline numbers:

| field | meaning |
|---|---|
| `n_before` | localizations entering the step |
| `n_after` | localizations kept |
| `n_rejected` | `n_before - n_after` (the isolated localizations dropped) |
| `threshold` | the minimum-neighbor threshold applied (chosen or supplied) |

`DensityFilterInfo` carries the same `n_before`, `n_after`, `threshold` plus
`elapsed_s`.

`neighbor_histogram.png` shows how many neighbors the localizations have, the threshold, and in orange what false
localizations would give, at most. `stats.md` gives their share. A reasonable filter rejects about that share; with
`:auto` a share above 80 % gives the threshold 0 and a warning.

## Notes & caveats

- **Run it late, and order matters.** Neighbor counts depend on the entire
  localization set, so running before drift correction or frame connection
  inflates apparent isolation. The step is repeatable — re-run with a different
  `n_sigma`/`min_neighbors` to tune.
- **`:auto` takes false localizations to be spread evenly over the camera's field.** Where they lie only on a cell, they
  have more neighbors by chance than random places in the whole field, and more of them pass.
- **It is a pure spatial filter.** Coordinates and uncertainties are unchanged;
  only emitters are removed.
- The coarse KD-tree radius uses the *global* maximum ``\sigma``; the exact
  per-pair uncertainty test is what determines neighbor membership.

## References

This is a native SMLMAnalysis step with no external method citation; the
automatic threshold is described above.
See the [API Reference](@ref) for `DensityFilterConfig` and
[`DensityFilterInfo`](@ref).
