"""
Drift correction step - uses SMLMDriftCorrection.DriftConfig directly.

No wrapper config -- the upstream DriftConfig is used as a pipeline step
(the `DriftConfig` alias itself lives in SMLMAnalysis.jl, next to the other
upstream aliases). Intershift warnings are always checked and emitted at
PROGRESS verbosity.
"""

# Override step_name to keep backward-compatible output directory naming
step_name(::SMLMDriftCorrection.DriftConfig) = "driftcorrect"

# Fewest localizations at which a chunk of a movie finds its place among the others (the guide's drift page).
const _MIN_PER_CHUNK = 500

# Localizations in the emptiest chunk, for datasets split into `n` chunks of equal length.
function _fewest_in_a_chunk(smld, n)
    counts = zeros(Int, n, smld.n_datasets)
    for e in smld.emitters
        counts[clamp(cld(e.frame * n, max(smld.n_frames, 1)), 1, n), e.dataset] += 1
    end
    return minimum(counts)
end

"""
    driftcorrect_step(smld, cfg; outdir, step_number, verbose) -> (corrected_smld, DriftInfo, summary)

Run drift correction on `smld`, returning the corrected SMLD as the primary
result, the upstream DriftInfo, and a `summary` NamedTuple
(`drift_model`, `n_datasets`, `inter_shifts`, `max_intershift`, `max_drift`) so
`analyze` below does not have to recompute the drift-summary numbers it needs
for the pipeline's `StepInfo`.

# Returns
`(corrected_smld, DriftInfo, summary)`
"""
function driftcorrect_step(
        smld::BasicSMLD, cfg::SMLMDriftCorrection.DriftConfig;
        outdir::Union{String, Nothing} = nothing,
        step_number::Int = 0,
        verbose::Int = Verbosity.STANDARD,
        checkpoint::Int = Checkpoint.EXPENSIVE
    )
    v = verbose
    dir = step_outdir(outdir, step_number, cfg)

    # Log info
    wants_chunks = cfg.n_chunks > 0 || cfg.chunk_frames > 0
    if wants_chunks && cfg.dataset_mode != :continuous
        @warn "DriftConfig: n_chunks/chunk_frames have no effect with dataset_mode=$(repr(cfg.dataset_mode)); " *
            "SMLMDriftCorrection splits datasets into chunks only with dataset_mode=:continuous"
        wants_chunks = false
    end
    if wants_chunks
        chunks_info = cfg.n_chunks > 0 ? "$(cfg.n_chunks) chunks" : "$(cfg.chunk_frames) frames/chunk"
        v >= Verbosity.PROGRESS && @info "[$step_number] $(step_name(cfg))" degree = cfg.degree dataset_mode = cfg.dataset_mode chunks = chunks_info
    else
        v >= Verbosity.PROGRESS && @info "[$step_number] $(step_name(cfg))" degree = cfg.degree dataset_mode = cfg.dataset_mode
    end

    # Config dispatch with verbose injected from pipeline verbosity
    drift_cfg = SMLMDriftCorrection.DriftConfig(;
        (f => getfield(cfg, f) for f in fieldnames(SMLMDriftCorrection.DriftConfig) if f != :verbose)...,
        verbose = v >= Verbosity.DETAILED ? 1 : 0
    )
    t = @elapsed (corrected_smld, drift_info) = SMLMDriftCorrection.driftcorrect(smld, drift_cfg)

    drift_model = drift_info.model
    # The model holds one entry per dataset, or per chunk when :continuous datasets are split.
    n_model = drift_model.ndatasets
    part = n_model > smld.n_datasets ? "chunk" : "dataset"
    n_frames = smld.n_frames

    # Calculate inter-shift magnitudes (in nm)
    inter_shifts = _calc_inter_shifts(drift_model)
    max_intershift = n_model > 1 ? maximum(inter_shifts[2:end]) : 0.0

    # Calculate max drift (mode-aware reference frame, see _drift_nm)
    max_drift = _calc_max_drift(drift_model, cfg.dataset_mode)

    # Diagnostic warnings (always check, warn at PROGRESS level)
    if part == "chunk" && v >= Verbosity.PROGRESS
        fewest = _fewest_in_a_chunk(smld, n_model ÷ smld.n_datasets)
        fewest < _MIN_PER_CHUNK && @warn "  One of the $n_model chunks holds only $fewest localizations. With fewer than about $_MIN_PER_CHUNK, a chunk " *
            "can be laid on the wrong structure. Use fewer chunks, or one polynomial over the whole movie (no chunk_frames)"
    end
    intershift_threshold_nm = 500.0
    if cfg.dataset_mode == :registered && max_intershift > intershift_threshold_nm
        v >= Verbosity.PROGRESS && @warn "  Large inter-dataset shifts detected ($(round(max_intershift, digits = 1))nm). " *
            "If data was acquired without registration, consider dataset_mode=:continuous"
    end
    if cfg.dataset_mode == :continuous && max_intershift > intershift_threshold_nm
        v >= Verbosity.PROGRESS && @warn "  Large inter-$(part) shifts ($(round(max_intershift, digits = 1))nm) " *
            "from the first; in continuous mode this is accumulated drift, or a chunk laid on the wrong structure: " *
            "look for jumps in drift_trajectory.png"
    end

    if dir !== nothing
        converged = hasproperty(drift_info, :converged) ? drift_info.converged : nothing
        iterations = hasproperty(drift_info, :iterations) ? drift_info.iterations : nothing
        _save_driftcorrect_outputs!(dir, drift_model, cfg, v, t, max_drift, inter_shifts, n_frames, smld.n_datasets, converged, iterations, drift_info, corrected_smld)

        if checkpoint >= Checkpoint.EXPENSIVE
            _save_step_smld(
                dir, corrected_smld;
                filename = "smld_corrected.h5",
                drift_model = drift_model
            )
        end
    end

    v >= Verbosity.PROGRESS && @info "  -> max drift $(round(max_drift, digits = 1))nm " *
        "from $(_drift_reference(cfg.dataset_mode)), max inter-$(part) shift " *
        "$(round(max_intershift, digits = 1))nm ($(round(t, digits = 2))s)"
    summary = (
        drift_model = drift_model, n_datasets = smld.n_datasets, inter_shifts = inter_shifts,
        max_intershift = max_intershift, max_drift = max_drift,
    )
    return (corrected_smld, drift_info, summary)
end

"""
    analyze(smld, cfg::SMLMDriftCorrection.DriftConfig; outdir, step_number, verbose, checkpoint) -> (corrected_smld, StepInfo)

Run drift correction on localizations.
"""
function analyze(
        smld::BasicSMLD, cfg::SMLMDriftCorrection.DriftConfig;
        outdir = nothing, step_number::Int = 0, verbose::Int = Verbosity.STANDARD,
        checkpoint::Int = Checkpoint.EXPENSIVE
    )
    n_frames = smld.n_frames
    t = @elapsed (corrected, drift_info, ds) = driftcorrect_step(
        smld, cfg;
        outdir = outdir, step_number = step_number, verbose = verbose, checkpoint = checkpoint
    )

    converged = hasproperty(drift_info, :converged) ? drift_info.converged : nothing
    iterations = hasproperty(drift_info, :iterations) ? drift_info.iterations : nothing
    entropy = hasproperty(drift_info, :entropy) ? drift_info.entropy : nothing
    backend = hasproperty(drift_info, :backend) ? drift_info.backend : nothing

    summary = Dict{Symbol, Any}(
        :max_drift_nm => round(ds.max_drift, digits = 1),
        :max_intershift_nm => round(ds.max_intershift, digits = 1),
        :n_datasets => ds.n_datasets,
        :n_frames => n_frames,
        :dataset_mode => cfg.dataset_mode,
        :quality => cfg.quality,
        :converged => converged,
        :iterations => iterations,
        :entropy => entropy,
        :backend => backend,
    )

    return (corrected, StepInfo(step_number, cfg, t, summary; info = drift_info))
end

"""Calculate inter-dataset shift magnitudes in nm (Euclidean distance)"""
function _calc_inter_shifts(drift_model)
    n_datasets = drift_model.ndatasets
    shifts = Float64[]
    for ds in 1:n_datasets
        dx = drift_model.inter[ds].dm[1] * 1000  # um to nm
        dy = drift_model.inter[ds].dm[2] * 1000
        push!(shifts, sqrt(dx^2 + dy^2))
    end
    return shifts
end

"""
    _drift_nm(drift_model, ds, dataset_mode) -> (dx, dy)

Per-axis drift of model dataset `ds` in nm, measured from a reference frame.
`:continuous`: the acquisition's first frame (the first point of
`drift_trajectory(drift_model; dataset = 1)`), so the inter shifts of later chunks
are accumulated drift and stay in it. Otherwise (`:registered`): this dataset's own
first frame, which cancels its inter shift (a registration offset, reported by
`_calc_inter_shifts`).
"""
function _drift_nm(drift_model, ds::Int, dataset_mode::Symbol)
    DC = SMLMDriftCorrection
    traj = DC.drift_trajectory(drift_model; dataset = ds)
    ref = dataset_mode == :continuous ? DC.drift_trajectory(drift_model; dataset = 1) : traj
    return ((traj.x .- ref.x[1]) .* 1000, (traj.y .- ref.y[1]) .* 1000)
end

"""Words for the reference frame of `_drift_nm` in `dataset_mode`, for the outputs."""
function _drift_reference(dataset_mode::Symbol)
    dataset_mode == :continuous && return "the acquisition's first frame"
    return "each dataset's first frame"
end

"""
    _calc_max_drift(drift_model, dataset_mode) -> nm

Largest per-axis drift (nm) over all datasets, from `_drift_nm`. In `:registered` mode
this excludes each dataset's inter shift, which `_calc_inter_shifts` reports. In
`:continuous` mode the inter shifts are accumulated drift, so they are included.
"""
function _calc_max_drift(drift_model, dataset_mode::Symbol)
    max_drift = 0.0
    for ds in 1:drift_model.ndatasets
        dx, dy = _drift_nm(drift_model, ds, dataset_mode)
        max_drift = max(max_drift, maximum(abs.(dx)), maximum(abs.(dy)))
    end
    return max_drift
end

function _save_driftcorrect_outputs!(
        dir::String, drift_model, cfg::SMLMDriftCorrection.DriftConfig, v::Int, t::Float64,
        max_drift::Float64, inter_shifts::Vector{Float64}, n_frames::Int, n_datasets::Int,
        converged::Union{Bool, Nothing}, iterations::Union{Int, Nothing}, drift_info,
        corrected_smld = nothing
    )
    mkpath(dir)
    _save_config!(dir, cfg)
    _save_info!(dir, drift_info)

    if v >= Verbosity.STANDARD
        _write_drift_stats(
            dir, cfg, drift_model, t, max_drift, inter_shifts, n_frames, converged, iterations, drift_info;
            n_datasets = n_datasets
        )
        _save_drift_figures(dir, drift_model, n_frames, cfg.dataset_mode; chunked = drift_model.ndatasets > n_datasets)
        corrected_smld === nothing ||
            _save_drift_residual_variance(dir, corrected_smld, v)
    end

    return if v >= Verbosity.DETAILED
        _save_drift_detailed(
            dir, drift_model, n_frames, inter_shifts, cfg.dataset_mode;
            chunked = drift_model.ndatasets > n_datasets
        )
    end
end

function _write_drift_stats(
        dir, cfg, drift_model, t, max_drift, inter_shifts, n_frames,
        converged::Union{Bool, Nothing}, iterations::Union{Int, Nothing},
        drift_info = nothing; n_datasets::Int = drift_model.ndatasets
    )
    # The model holds one entry per dataset, or per chunk when datasets were split.
    n_model = drift_model.ndatasets
    chunked = n_model > n_datasets
    part = chunked ? "Chunk" : "Dataset"
    max_intershift = n_model > 1 ? maximum(inter_shifts[2:end]) : 0.0

    mode_str = cfg.dataset_mode == :continuous ? "Continuous" : "Registered"

    filepath = joinpath(dir, "stats.md")
    return open(filepath, "w") do io
        println(io, "# Drift Correction Statistics\n")
        println(io, "## Summary")
        println(io, "- **Mode**: $mode_str ($(cfg.dataset_mode))")
        println(io, "- **Quality**: $(cfg.quality)")
        if cfg.quality == :iterative && converged !== nothing
            println(io, "- **Converged**: $(converged)")
            println(io, "- **Iterations**: $(iterations)")
        end
        println(
            io, "- **Max drift**: $(round(max_drift, digits = 1)) nm from " *
                _drift_reference(cfg.dataset_mode)
        )
        if n_model > 1
            println(io, "- **Max inter-$(lowercase(part)) shift**: $(round(max_intershift, digits = 1)) nm")
        end
        println(io, "- **Datasets**: $n_datasets")
        chunked && println(io, "- **Chunks per dataset**: $(n_model ÷ n_datasets)")
        println(io, "- **Frames per dataset**: $n_frames")
        println(io, "- **Time**: $(round(t, digits = 2))s")

        # Entropy and convergence diagnostics
        if drift_info !== nothing
            entropy = hasproperty(drift_info, :entropy) ? drift_info.entropy : nothing
            if entropy !== nothing
                println(io, "- **Final entropy**: $(round(entropy, sigdigits = 6))")
            end
            backend = hasproperty(drift_info, :backend) ? drift_info.backend : nothing
            if backend !== nothing
                println(io, "- **Backend**: $backend")
            end
        end

        println(io, "")
        println(io, "## Parameters")
        println(io, "- degree: $(cfg.degree)")
        println(io, "- dataset_mode: $(cfg.dataset_mode)")
        println(io, "- quality: $(cfg.quality)")
        if cfg.n_chunks > 0
            println(io, "- n_chunks: $(cfg.n_chunks)")
        end
        if cfg.chunk_frames > 0
            println(io, "- chunk_frames: $(cfg.chunk_frames)")
        end
        if cfg.auto_roi
            println(io, "- auto_roi: true")
        end

        if n_model > 1
            println(io, "")
            println(io, "## Inter-$part Shifts")
            println(io, "| $part | Shift (nm) |")
            println(io, "|---------|------------|")
            for (ds, shift) in enumerate(inter_shifts)
                println(io, "| $ds | $(round(shift, digits = 1)) |")
            end
        end

        # Entropy history (iterative quality)
        if drift_info !== nothing && hasproperty(drift_info, :history) && drift_info.history !== nothing && !isempty(drift_info.history)
            h = drift_info.history
            println(io, "")
            println(io, "## Entropy History")
            println(io, "- **Initial**: $(round(h[1], sigdigits = 6))")
            println(io, "- **Final**: $(round(h[end], sigdigits = 6))")
            # The entropy can sit near zero and take either sign, so a percent change means
            # nothing; report the decrease itself, in SMLMDriftCorrection's entropy units.
            println(io, "- **Decrease**: $(round(h[1] - h[end], sigdigits = 6))")
            println(io, "- **Iterations**: $(length(h))")
        end

        # ROI auto-selection
        if drift_info !== nothing && hasproperty(drift_info, :roi_indices) && drift_info.roi_indices !== nothing
            println(io, "")
            println(io, "## Auto-ROI")
            println(io, "- **Emitters used**: $(length(drift_info.roi_indices)) / total")
        end
    end
end

const RESIDUAL_MAX_LOCS = 150_000

"""
    _save_drift_residual_variance(dir, corrected_smld, v)

Residuals of the corrected positions against frame -> `drift_residual_variance.png` (+ how to
read it in `residual_variance.md`).

The trajectory plot shows the drift the model REMOVED; this shows what is LEFT. Via
`SMLMDriftCorrection.position_frame_correlation`, each localization gets a residual against the
mean of its K nearest spatial neighbours. A binned mean that leaves zero, or a variance that grows
with frame, is uncorrected drift. A flat figure does not show that the correction is right. The
correlation of the residuals with frame number is not reported: it sees only a trend linear in
frame number, which every fit removes, and was lower for some wrong corrections of simulated data
than for the right one.

Panels: (1) binned residual variance vs frame -- flat = good; (2) binned residual MEAN vs frame
-- the systematic part, should sit on zero; (3) inter-dataset residuals (multi-dataset only),
i.e. leftover registration error.

Subsampled to RESIDUAL_MAX_LOCS because the diagnostic is a K-nearest-neighbour search and these
cells reach 1.3M localizations. Sampling is deterministic (fixed stride, not RNG) so re-running
a cell gives the same figure.
"""
function _save_drift_residual_variance(dir, corrected_smld, v::Int)
    DC = SMLMDriftCorrection
    emitters = corrected_smld.emitters
    n = length(emitters)
    n < 200 && return nothing     # too few localizations for a meaningful residual estimate

    smld_diag = corrected_smld
    if n > RESIDUAL_MAX_LOCS
        stride = cld(n, RESIDUAL_MAX_LOCS)
        smld_diag = _smld_with_emitters(corrected_smld, emitters[1:stride:end])
        v >= Verbosity.DETAILED &&
            @info "    residual diagnostic subsampled $(n) -> $(length(smld_diag.emitters)) locs (stride $stride)"
    end

    local intra, inter
    try
        intra = DC.position_frame_correlation(smld_diag; K = 20, mode = :intra)
        inter = smld_diag.n_datasets > 1 ?
            DC.position_frame_correlation(smld_diag; K = 20, mode = :inter) : nothing
    catch err
        v >= Verbosity.PROGRESS &&
            @warn "  residual-variance diagnostic failed; skipping" exception = err
        return nothing
    end

    fig = Figure(size = (1500, 400))
    ax1 = Axis(
        fig[1, 1]; xlabel = "Frame", ylabel = "residual variance (nm²)",
        title = "Residual variance vs frame"
    )
    ax2 = Axis(
        fig[1, 2]; xlabel = "Frame", ylabel = "mean residual (nm)",
        title = "Systematic residual (should be 0)"
    )

    for pd in intra.per_dataset
        length(pd.frames) < 50 && continue
        for (res, col) in ((pd.residuals_x, :steelblue), (pd.residuals_y, :crimson))
            res === nothing && continue
            ctr, vv, mm = _bin_residuals(pd.frames, res .* 1000)   # um -> nm
            isempty(ctr) && continue
            lines!(ax1, ctr, vv; color = (col, 0.5))
            lines!(ax2, ctr, mm; color = (col, 0.5))
        end
    end
    hlines!(ax2, [0.0]; color = (:black, 0.6), linestyle = :dash)

    if inter !== nothing && inter.residuals_x !== nothing
        ctrx, _, mmx = _bin_residuals(Float64.(inter.dataset_indices), inter.residuals_x .* 1000)
        ctry, _, mmy = _bin_residuals(Float64.(inter.dataset_indices), inter.residuals_y .* 1000)
        # Skip the panel entirely when binning yields nothing (e.g. metadata says
        # n_datasets > 1 but every localization sits in one dataset): an axis with no
        # labelled plots makes axislegend throw and would take the whole step down.
        if !isempty(ctrx) || !isempty(ctry)
            ax3 = Axis(
                fig[1, 3]; xlabel = "Dataset index", ylabel = "residual (nm)",
                title = "Inter-dataset residual (registration)"
            )
            isempty(ctrx) || lines!(ax3, ctrx, mmx; color = :steelblue, label = "x")
            isempty(ctry) || lines!(ax3, ctry, mmy; color = :crimson, label = "y")
            hlines!(ax3, [0.0]; color = (:black, 0.6), linestyle = :dash)
            axislegend(ax3; position = :lt, framevisible = false)
        end
    end

    save(joinpath(dir, "drift_residual_variance.png"), fig)

    open(joinpath(dir, "residual_variance.md"), "w") do io
        println(io, "# Residual Drift Variance\n")
        println(io, "Residual of each localization vs the mean of its K=20 nearest neighbours, against")
        println(io, "frame and, for several datasets, dataset index: drift_residual_variance.png.")
        println(io, "A mean that leaves zero, or a variance that grows, is drift that is left. It is")
        println(io, "larger than the figure shows, since the neighbours drifted too, and a flat figure")
        println(io, "does not show that the correction is right.\n")
        println(
            io, "- **Localizations used**: $(length(smld_diag.emitters))",
            n > RESIDUAL_MAX_LOCS ? " (subsampled from $n)" : ""
        )
    end
    return nothing
end

"""bin values against x, returning (centres, variance, mean) with sparse bins dropped.

`nbins` ADAPTS to the sample size: a fixed 40 bins silently produced empty panels on the
sparse cells (576 locs over 5 datasets => ~3 per bin, all below the 5-point floor). Aim for
~25 points per bin, clamped to [5, 40]."""
function _bin_residuals(x::AbstractVector, y::AbstractVector; nbins::Int = 0)
    (isempty(x) || length(x) != length(y)) && return (Float64[], Float64[], Float64[])
    nbins = nbins > 0 ? nbins : clamp(length(x) ÷ 25, 5, 40)
    lo, hi = extrema(x)
    hi <= lo && return (Float64[], Float64[], Float64[])
    w = (hi - lo) / nbins
    ctr = Float64[]; vv = Float64[]; mm = Float64[]
    for b in 1:nbins
        l = lo + (b - 1) * w; r = l + w
        idx = b == nbins ? findall(v -> l <= v <= r, x) : findall(v -> l <= v < r, x)
        length(idx) < 5 && continue
        push!(ctr, l + w / 2); push!(vv, var(@view y[idx])); push!(mm, mean(@view y[idx]))
    end
    return (ctr, vv, mm)
end

"rebuild an SMLD of the same type with a different emitter vector (for subsampling)"
function _smld_with_emitters(smld::BasicSMLD, emitters)
    return BasicSMLD(emitters, smld.camera, smld.n_frames, smld.n_datasets, copy(smld.metadata))
end

function _save_drift_figures(dir, drift_model, n_frames, dataset_mode::Symbol; chunked::Bool = false)
    DC = SMLMDriftCorrection
    n_datasets = drift_model.ndatasets
    continuous = dataset_mode == :continuous

    return if n_datasets == 1
        # Single dataset - use drift_trajectory
        traj = DC.drift_trajectory(drift_model; dataset = 1)
        drift_x = traj.x .* 1000  # um to nm
        drift_y = traj.y .* 1000

        fig = Figure(size = (1200, 400))

        ax1 = Axis(fig[1, 1], xlabel = "Frame", ylabel = "X Drift (nm)", title = "X Drift")
        lines!(ax1, traj.frames, drift_x, color = :blue)
        hlines!(ax1, [0], color = :gray, linestyle = :dash)

        ax2 = Axis(fig[1, 2], xlabel = "Frame", ylabel = "Y Drift (nm)", title = "Y Drift")
        lines!(ax2, traj.frames, drift_y, color = :red)
        hlines!(ax2, [0], color = :gray, linestyle = :dash)

        ax3 = Axis(fig[1, 3], xlabel = "X (nm)", ylabel = "Y (nm)", title = "XY Path", aspect = DataAspect())
        lines!(ax3, drift_x, drift_y, color = :black)
        scatter!(ax3, [drift_x[1]], [drift_y[1]], color = :green, markersize = 10)
        scatter!(ax3, [drift_x[end]], [drift_y[end]], color = :red, markersize = 10)

        save(joinpath(dir, "drift_trajectory.png"), fig)
    else
        # Multi-dataset: always show global frame continuous view
        _save_continuous_drift_figure(dir, drift_model, n_frames; chunked = chunked, continuous = continuous)
    end
end

"""Plot drift trajectory with global frame view for multi-dataset acquisitions.
Uses drift_trajectory default mode (inter + intra per chunk) so boundary
discontinuities between chunks are visible as gaps."""
function _save_continuous_drift_figure(dir, drift_model, n_frames; chunked::Bool = false, continuous::Bool = true)
    DC = SMLMDriftCorrection
    n_datasets = drift_model.ndatasets

    # Default mode: inter[ds] + intra[ds] per chunk, preserving boundary gaps
    traj = DC.drift_trajectory(drift_model)

    # Anchor at origin (subtract first point)
    drift_x = (traj.x .- traj.x[1]) .* 1000  # um to nm
    drift_y = (traj.y .- traj.y[1]) .* 1000

    mode_str = continuous ? "Continuous" : "Registered"
    label = chunked ? "Chunk" : "Dataset"
    fig = Figure(size = (1200, 600))

    total_frames = maximum(traj.frames)

    colors = [
        :blue, :red, :green, :orange, :purple, :cyan, :magenta, :brown,
        :darkblue, :darkred, :darkgreen, :darkorange, :violet, :teal, :pink, :chocolate,
        :navy, :crimson, :forestgreen, :coral,
    ]

    # Top row: X and Y drift vs frame, per-chunk segments
    top = fig[1, 1:2] = GridLayout()
    ax1 = Axis(
        top[1, 1], xlabel = "Global Frame", ylabel = "X Drift (nm)",
        title = "X Drift ($(n_datasets) $(lowercase(label))s, $mode_str)"
    )
    hlines!(ax1, [0], color = :gray, linestyle = :dash)

    ax2 = Axis(
        top[1, 2], xlabel = "Global Frame", ylabel = "Y Drift (nm)",
        title = "Y Drift"
    )
    hlines!(ax2, [0], color = :gray, linestyle = :dash)

    for ds in 1:n_datasets
        mask = traj.dataset .== ds
        c = colors[mod1(ds, length(colors))]
        lines!(ax1, traj.frames[mask], drift_x[mask], color = c)
        lines!(ax2, traj.frames[mask], drift_y[mask], color = c)
    end
    xlims!(ax1, 1, total_frames)
    xlims!(ax2, 1, total_frames)

    # Bottom row: XY trajectory per-chunk
    bottom = fig[2, 1:2] = GridLayout()
    ax3 = Axis(
        bottom[1, 1], xlabel = "X (nm)", ylabel = "Y (nm)",
        title = "XY Drift Trajectory", aspect = DataAspect()
    )

    for ds in 1:n_datasets
        mask = traj.dataset .== ds
        c = colors[mod1(ds, length(colors))]
        lines!(ax3, drift_x[mask], drift_y[mask], color = c, linewidth = 1.0, label = "$label $ds")
    end

    # Mark start and end
    first_idx = argmin(traj.frames)
    last_idx = argmax(traj.frames)
    scatter!(ax3, [drift_x[first_idx]], [drift_y[first_idx]], color = :green, markersize = 12, label = "Start")
    scatter!(ax3, [drift_x[last_idx]], [drift_y[last_idx]], color = :red, markersize = 12, label = "End")

    if n_datasets <= 8
        Legend(bottom[1, 2], ax3, framevisible = false)
    end

    return save(joinpath(dir, "drift_trajectory.png"), fig)
end

function _save_drift_detailed(
        dir, drift_model, n_frames, inter_shifts, dataset_mode::Symbol; chunked::Bool = false
    )
    n_datasets = drift_model.ndatasets

    filepath = joinpath(dir, "per_dataset.md")
    return open(filepath, "w") do io
        label = chunked ? "Chunk" : "Dataset"
        println(io, "# Per-$label Drift Details\n")
        println(io, "Drift measured from $(_drift_reference(dataset_mode)).\n")
        println(io, "| $label | Max X (nm) | Max Y (nm) | Inter-Shift (nm) |")
        println(io, "|---------|------------|------------|------------------|")

        for ds in 1:n_datasets
            drift_x, drift_y = _drift_nm(drift_model, ds, dataset_mode)
            inter = inter_shifts[ds]
            println(io, "| $ds | $(round(maximum(abs.(drift_x)), digits = 1)) | $(round(maximum(abs.(drift_y)), digits = 1)) | $(round(inter, digits = 1)) |")
        end
    end
end
