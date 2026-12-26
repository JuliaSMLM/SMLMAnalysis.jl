```@meta
CurrentModule = SMLMAnalysis
```

# [Edge Classification](@id edgeclassify-step)

Cellular SMLM data has a boundary: localizations belong to a cell interior, sit on
its membrane, or fall outside it in the surrounding background. The edge
classification step carves one or more **cell masks** directly from the
localization cloud and labels every localization `:interior` / `:membrane` /
`:outside`. It is backed by
[SMLMClustering](https://github.com/JuliaSMLM/SMLMClustering.jl) and, like
clustering, is selected entirely by the **type** of its config:

- `KdeValleyConfig` — the dSTORM-tuned default. Finds the cell boundary from a KDE
  valley between the dense interior and the sparse background.
- `OuterPolygonConfig` — carves the outer ring of the dominant cell as a polygon.

Both are `<: AbstractEdgeClassifyConfig`, re-exported from SMLMClustering as `const`
aliases, so they are available unqualified after `using SMLMAnalysis`.

```julia
(smld, info) = analyze(smld, KdeValleyConfig())     # → (smld, StepInfo)
(smld, info) = analyze(smld, OuterPolygonConfig())
```

## Non-destructive by design

The step is **state-modifying but emitter-preserving**: the returned SMLD wraps the
*same* emitters — nothing is filtered out. The authoritative per-emitter class is
**not** written back onto the emitters (a per-emitter side-list would desync the
moment a downstream step subsets emitters); it lives in the step's
`EdgeClassifyInfo`, reached at the classify point:

```julia
using SMLMClustering   # Pkg.add("SMLMClustering") — needed to call these accessors directly
(smld, step_info) = analyze(smld, KdeValleyConfig())
info = step_info.info                 # ::SMLMClustering.EdgeClassifyInfo
info.class                            # per-emitter Vector{Symbol}
SMLMClustering.interior_mask(info)      # BitVector of the :interior emitters
SMLMClustering.in_cell(info)            # :interior ∪ :membrane
SMLMClustering.interior_fraction(info)  # scalar summary
```

Only the cell-mask **geometry** travels downstream, mirrored into `metadata`:

- `metadata["edge_cells"]` — the `MultiCellMask` (`Vector{CellPolygon}`, largest-first)
- `metadata["edge_outer_polygon"]` — the dominant cell's outer ring (back-compat)

A later spatial-statistics step can use that geometry as its observation region:
`HopkinsConfig(region = :metadata)` draws its random reference points inside the cell. The
localizations it compares them with are all those in the `smld`, so for an estimate of the
cell alone keep only those inside first (`SMLMAnalysis.in_cell(info.info)`). The default, `region = nothing`, uses the bounding box of the data and ignores
the mask, which reads as falsely clustered when the cell does not fill the box.

## When to use

- Run late in the pipeline, on a cleaned `BasicSMLD`, when downstream analysis must
  distinguish cell interior from membrane or background — e.g. restricting a Hopkins
  clustering-tendency estimate to the cell, or reporting an interior fraction.
- Because it removes nothing, it is safe to run before clustering or rendering; the
  emitters and their ordering are unchanged.

## Outputs

At `verbose >= STANDARD` with an `outdir`, the step writes `config.toml`, `info.toml`,
and an edge report (diagnostics plus figures) under `{step}_edgeclassify/`. The
StepInfo summary records the gate `:method`, emitter counts, and the number of cells.

See the [SMLMClustering documentation](https://github.com/JuliaSMLM/SMLMClustering.jl)
for the algorithm details and the full per-config parameter list.

## References

Edge classification is a method native to
[SMLMClustering](https://github.com/JuliaSMLM/SMLMClustering.jl) (`KdeValleyConfig`
/ `OuterPolygonConfig`). The outer-cell boundary is built from an
alpha-shape / concave-hull of the localization cloud. `KdeValleyConfig` cuts a kernel
density at a valley of its distribution; SR-Tesseler, a related method, cuts a density from
Voronoi cells at a multiple of the mean density:

- F. Levet, *et al.* "SR-Tesseler: a method to segment and quantify
  localization-based super-resolution microscopy data." *Nature Methods* **12**,
  1065–1071 (2015). [doi:10.1038/nmeth.3579](https://doi.org/10.1038/nmeth.3579)

See the [SMLMClustering edge-classification docs](https://github.com/JuliaSMLM/SMLMClustering.jl)
for the boundary-extraction algorithms and their references.
