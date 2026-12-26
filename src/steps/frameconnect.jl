"""
Frame connection step - uses SMLMFrameConnection.FrameConnectConfig directly.

No wrapper config -- the upstream FrameConnectConfig is used as a pipeline step.
Calibration is optionally enabled via FrameConnectConfig.calibration field.
"""

"""
    frameconnect_step(smld, cfg; outdir, step_number, verbose) -> (combined_smld, FrameConnectInfo)

Run frame connection on `smld`, returning the combined (recombined) SMLD as the
primary result, plus the upstream FrameConnectInfo.

When `cfg.calibration` is set, uncertainty calibration is applied before combination:
link -> calibrate -> combine (single pass with correct weights).

# Returns
`(combined_smld, FrameConnectInfo)`
"""
function frameconnect_step(
        smld::BasicSMLD, cfg::SMLMFrameConnection.FrameConnectConfig;
        outdir::Union{String, Nothing} = nothing,
        step_number::Int = 0,
        verbose::Int = Verbosity.STANDARD,
        checkpoint::Int = Checkpoint.EXPENSIVE
    )
    v = verbose
    dir = step_outdir(outdir, step_number, cfg)

    v >= Verbosity.PROGRESS && @info "[$step_number] $(step_name(cfg))" max_frame_gap = cfg.max_frame_gap

    n_before = length(smld.emitters)

    # Config dispatch: returns (combined, FrameConnectInfo) where FrameConnectInfo contains .connected
    t = @elapsed (combined, connect_info) = SMLMFrameConnection.frameconnect(smld, cfg)

    n_after = length(combined.emitters)
    compression = n_after == 0 ? 0.0 : n_before / n_after

    if dir !== nothing
        _save_frameconnect_outputs!(dir, cfg, v, t, connect_info)

        if checkpoint >= Checkpoint.EXPENSIVE
            _save_step_smld(dir, combined; filename = "smld_combined.h5")
        end
    end

    cal = connect_info.calibration
    if cal !== nothing && cal.calibration_applied && v >= Verbosity.PROGRESS
        @info "  Calibration: k=$(round(cal.k_scale, digits = 2)), sigma_motion=$(round(cal.sigma_motion_nm, digits = 1))nm, chi2=$(round(cal.mean_chi2, digits = 2))"
    end

    if v >= Verbosity.PROGRESS
        dropped = connect_info.n_filtered > 0 ? ", $(connect_info.n_filtered) dropped by track_length" : ""
        @info "  -> $n_after tracks ($(round(compression, digits = 1))x)$dropped ($(round(t, digits = 2))s)"
    end
    return (combined, connect_info)
end

function _step_summary(info::SMLMFrameConnection.FrameConnectInfo)
    d = Dict{Symbol, Any}(
        :n_before => info.n_input,
        :n_after => info.n_combined,
        :n_filtered => info.n_filtered,
        :compression => info.n_combined == 0 ? 0.0 : round(info.n_input / info.n_combined, digits = 1),
    )
    cal = info.calibration
    if cal !== nothing && cal.calibration_applied
        d[:k_scale] = round(cal.k_scale, digits = 2)
        d[:sigma_motion_nm] = round(cal.sigma_motion_nm, digits = 1)
        d[:mean_chi2] = round(cal.mean_chi2, digits = 2)
    end
    return d
end

"""
    analyze(smld, cfg::SMLMFrameConnection.FrameConnectConfig; outdir, step_number, verbose, checkpoint) -> (combined_smld, StepInfo)

Run frame connection on localizations.
"""
function analyze(
        smld::BasicSMLD, cfg::SMLMFrameConnection.FrameConnectConfig;
        outdir = nothing, step_number::Int = 0, verbose::Int = Verbosity.STANDARD,
        checkpoint::Int = Checkpoint.EXPENSIVE
    )
    t = @elapsed (combined, connect_info) = frameconnect_step(
        smld, cfg;
        outdir = outdir, step_number = step_number, verbose = verbose, checkpoint = checkpoint
    )
    return (combined, StepInfo(step_number, cfg, t, _step_summary(connect_info); info = connect_info))
end

function _save_frameconnect_outputs!(
        dir::String, cfg::SMLMFrameConnection.FrameConnectConfig, v::Int, t::Float64, connect_info
    )
    mkpath(dir)
    _save_config!(dir, cfg)
    _save_info!(dir, connect_info)
    if connect_info.calibration !== nothing
        _save_info!(dir, connect_info.calibration; section = "calibration")
    end

    return if v >= Verbosity.STANDARD
        mean_length = _save_frameconnect_figures(dir, connect_info)
        _write_frameconnect_stats(dir, cfg, connect_info, t, mean_length)
        if connect_info.calibration !== nothing
            _save_calibration_figures(dir, connect_info.calibration, connect_info.connected)
        end
    end
end

# A rate measured on the tracks, with its standard error; NaN where they hold no answer.
_rate_text(rate, error) = isnan(rate) ? "not measured (the tracks hold no blinks of several frames, or max_frame_gap is below 2)" :
    "$(round(rate, digits = 3)) ± $(round(error, digits = 3))"

function _write_frameconnect_stats(dir, cfg, info, t, mean_length = NaN)
    n_before, n_after, n_filtered, cal = info.n_input, info.n_combined, info.n_filtered, info.calibration
    compression = n_after == 0 ? 0.0 : n_before / n_after

    filepath = joinpath(dir, "stats.md")
    return open(filepath, "w") do io
        println(io, "# Frame Connection Statistics\n")
        println(io, "## Summary")
        println(io, "- **Input localizations**: $n_before")
        println(io, "- **Output tracks**: $n_after")
        if n_filtered > 0
            println(io, "- **Tracks dropped (track_length)**: $n_filtered")
        end
        println(io, "- **Compression**: $(round(compression, digits = 1))x")
        println(io, "- **Time**: $(round(t, digits = 2))s")

        if n_after > 0
            println(io, "")
            println(io, "## Blinks (measured on the tracks)")
            isnan(mean_length) || println(io, "- **Localizations per track**: mean $(round(mean_length, digits = 2))")
            println(io, "- **k_off, the rate per frame at which a blink ends, dark or bleached**: $(_rate_text(info.k_off, info.k_off_sigma))")
            println(io, "- **Share of a blink's localizations that are missed**: $(_rate_text(info.p_miss, info.p_miss_sigma))")
            println(io, "- **Scatter of linked localizations**: $(round(info.uncertainty_scale, digits = 2)) times what their uncertainties allow (from 1, when these are right, to 3)")
        end

        # Calibration results
        if cal !== nothing && cal.calibration_applied
            println(io, "")
            println(io, "## Uncertainty Calibration")
            println(io, "- **k (CRLB scale)**: $(round(cal.k_scale, digits = 2))")
            println(io, "- **sigma_motion**: $(round(cal.sigma_motion_nm, digits = 1)) nm")
            println(io, "- **Mean chi2**: $(round(cal.mean_chi2, digits = 2)) (before calibration; 2.0 if the uncertainties were already right)")
            println(io, "- **R2**: $(round(cal.r_squared, digits = 3))")
            println(io, "- **Frame pairs**: $(cal.n_pairs)")
            if cal.n_tracks_filtered > 0
                println(io, "- **Tracks filtered (chi2)**: $(cal.n_tracks_filtered)")
            end
            isempty(cal.warning) || println(io, "- **Warning**: $(cal.warning)")
        elseif cal !== nothing && !cal.calibration_applied
            println(io, "")
            println(io, "## Uncertainty Calibration")
            println(io, "- **Status**: skipped ($(cal.warning))")
        end

        println(io, "")
        println(io, "## Parameters")
        println(io, "- max_frame_gap: $(cfg.max_frame_gap)")
        println(io, "- max_sigma_dist: $(cfg.max_sigma_dist)")
        if cfg.track_length !== nothing
            lo, hi = cfg.track_length
            hi_str = hi == Inf ? "∞" : string(hi)
            println(io, "- track_length: $(lo) - $(hi_str) locs/track")
        end
        if cfg.calibration !== nothing
            println(io, "- calibration.clamp_k_to_one: $(cfg.calibration.clamp_k_to_one)")
            if cfg.calibration.filter_high_chi2
                println(io, "- calibration.filter_high_chi2: true")
                println(io, "- calibration.chi2_filter_threshold: $(cfg.calibration.chi2_filter_threshold)")
            end
        end
    end
end

# Saves the histogram of localizations per track; returns their mean.
function _save_frameconnect_figures(dir, info)
    emitters = info.connected.emitters
    isempty(emitters) && return NaN

    # Track size histogram
    track_ids = [e.track_id for e in emitters]
    counts = Dict{Int, Int}()
    for tid in track_ids
        counts[tid] = get(counts, tid, 0) + 1
    end
    locs_per_track = collect(values(counts))
    mean_length = mean(locs_per_track)

    fig = Figure(size = (800, 500))
    ax = Axis(fig[1, 1], xlabel = "Localizations per Track", ylabel = "Count", title = "Track Size Distribution")
    max_locs = min(maximum(locs_per_track), 50)
    # Counts are integers: one bin per integer, edges at the half-integers, so each bar is
    # centered on its count (`bins = max_locs` spread the edges over the data range instead).
    # Tracks longer than `max_locs` are clamped into the last bar.
    hist!(ax, clamp.(locs_per_track, 1, max_locs), bins = 0.5:1:(max_locs + 0.5))
    vlines!(ax, [median(locs_per_track)], color = :red, linestyle = :dash, label = "Median")
    vlines!(ax, [mean_length], color = :blue, linestyle = :dot, label = "Mean")

    k_off = isnan(info.k_off) ? "not measured" : "$(_rate_text(info.k_off, info.k_off_sigma)) /frame"
    text!(
        ax, 0.95, 0.95,
        text = "Mean: $(round(mean_length, digits = 2)) localizations\nk_off: $k_off",
        align = (:right, :top),
        space = :relative,
        fontsize = 12
    )

    # Legend goes bottom-right (the right-skewed tail leaves it empty) so it does
    # not collide with the stats annotation anchored top-right.
    axislegend(ax, position = :rb)
    save(joinpath(dir, "track_histogram.png"), fig)

    return mean_length
end

# ============================================================
# Calibration diagnostic plots (data sourced from CalibrationResult)
# ============================================================

"""
Save calibration diagnostic plots from FrameConnectInfo.calibration.
Called when calibration was enabled and outdir is set.
"""
function _save_calibration_figures(
        dir, cal::SMLMFrameConnection.CalibrationResult,
        smld_connected::BasicSMLD
    )
    !cal.calibration_applied && return
    isempty(cal.bin_centers) && return

    _save_calibration_plot(dir, cal)
    _save_shift_histogram(dir, cal)
    return _save_drift_jitter_plot(dir, smld_connected, cal.k_scale)
end

"""
Plot uncertainty calibration: binned observed vs CRLB variance with WLS fit line.
FC stores bin data in μm²; convert to nm² for readable axes.
"""
function _save_calibration_plot(dir, cal::SMLMFrameConnection.CalibrationResult)
    # Convert from μm² to nm² (×1e6)
    bc_nm2 = cal.bin_centers .* 1.0e6
    bo_nm2 = cal.bin_observed .* 1.0e6
    A_nm2 = cal.A * 1.0e6
    B = cal.B  # dimensionless ratio

    fig = Figure(size = (700, 500))
    ax = Axis(
        fig[1, 1],
        xlabel = "CRLB Variance (nm², per-axis average)",
        ylabel = "Observed Variance (nm², per-axis average)",
        title = "Uncertainty Calibration: obs = A + B * CRLB"
    )

    # Data points. Grey out low-statistics bins: on dense data the high-CRLB bins
    # hold few pairs and their observed-variance estimate is unreliable (the chi²
    # pair filter also trims their large-displacement tail), which produces a
    # misleading plateau scattering below the fit/1:1. We de-emphasise bins holding
    # fewer than LOWN_FRAC of the most-populated bin so the figure does not read as
    # broken. bin_counts is provided by SMLMFrameConnection (>=5 per bin); guard for
    # older versions / fallback results that lack it or leave it empty.
    LOWN_FRAC = 0.05
    counts = hasproperty(cal, :bin_counts) ? cal.bin_counts : Int[]
    if length(counts) == length(bc_nm2) && !isempty(counts)
        reliable = counts .>= LOWN_FRAC * maximum(counts)
        any(reliable) && scatter!(
            ax, bc_nm2[reliable], bo_nm2[reliable],
            markersize = 8, color = :steelblue, label = "Binned data"
        )
        if any(.!reliable)
            scatter!(
                ax, bc_nm2[.!reliable], bo_nm2[.!reliable], markersize = 7,
                color = (:gray70, 0.5), strokecolor = :gray50, strokewidth = 1,
                label = "Low-N bins (<$(round(Int, 100 * LOWN_FRAC))% of peak)"
            )
        end
    else
        scatter!(ax, bc_nm2, bo_nm2, markersize = 8, color = :steelblue, label = "Binned data")
    end

    # 1:1 line
    x_range = range(minimum(bc_nm2), maximum(bc_nm2), length = 100)
    lines!(ax, collect(x_range), collect(x_range), color = :gray, linestyle = :dash, label = "1:1 (ideal)")

    # Fit line
    lines!(
        ax, collect(x_range), A_nm2 .+ B .* collect(x_range), color = :red, linewidth = 2,
        label = "Fit: A=$(round(A_nm2, sigdigits = 3)) nm², B=$(round(B, digits = 2))"
    )

    axislegend(ax, position = :lt)

    # Annotation with clamped/filtered info
    k_str = "k = $(round(cal.k_scale, digits = 2))"
    if cal.k_scale == 1.0 && B < 1.0
        k_str *= " (clamped)"
    end
    σ_str = "sigma_motion = $(round(cal.sigma_motion_nm, digits = 1)) nm"
    if cal.k_scale == 1.0 && cal.sigma_motion_nm == 0.0
        σ_str *= " (A clamped)"
    end
    pairs_str = "$(cal.n_pairs) pairs"
    if cal.n_tracks_filtered > 0
        filt_pct = round(100 * cal.n_tracks_filtered / (cal.n_tracks_used + cal.n_tracks_filtered), digits = 1)
        pairs_str *= " ($(filt_pct)% filtered)"
    end
    pairs_str *= ", R2=$(round(cal.r_squared, digits = 3))"

    text!(
        ax, 0.95, 0.05,
        text = "$k_str\n$σ_str\n$pairs_str",
        align = (:right, :bottom),
        space = :relative,
        fontsize = 12
    )

    return save(joinpath(dir, "uncertainty_calibration.png"), fig)
end

"""
Plot histogram of frame-to-frame shifts from calibration analysis.
"""
function _save_shift_histogram(dir, cal::SMLMFrameConnection.CalibrationResult)
    isempty(cal.frame_shifts) && return

    # Collect all shifts across datasets
    all_dx = Float64[]
    all_dy = Float64[]
    for (_, shifts) in cal.frame_shifts
        for (dx, dy) in shifts
            push!(all_dx, dx * 1000)  # Convert to nm
            push!(all_dy, dy * 1000)
        end
    end

    isempty(all_dx) && return

    fig = Figure(size = (900, 400))

    ax1 = Axis(fig[1, 1], xlabel = "DX (nm)", ylabel = "Count", title = "Frame-to-Frame X Shifts")
    hist!(ax1, all_dx, bins = 50, color = (:blue, 0.6))
    vlines!(ax1, [0], color = :red, linestyle = :dash)

    ax2 = Axis(fig[1, 2], xlabel = "DY (nm)", ylabel = "Count", title = "Frame-to-Frame Y Shifts")
    hist!(ax2, all_dy, bins = 50, color = (:red, 0.6))
    vlines!(ax2, [0], color = :blue, linestyle = :dash)

    # Annotate with std dev
    σ_dx = std(all_dx)
    σ_dy = std(all_dy)
    text!(
        ax1, 0.95, 0.95, text = "sigma = $(round(σ_dx, digits = 1)) nm",
        align = (:right, :top), space = :relative, fontsize = 11
    )
    text!(
        ax2, 0.95, 0.95, text = "sigma = $(round(σ_dy, digits = 1)) nm",
        align = (:right, :top), space = :relative, fontsize = 11
    )

    return save(joinpath(dir, "shift_histogram.png"), fig)
end

"""
    _linked_shifts(smld_connected) -> Dict(dataset => (; gframes, dx, dy, σ_dx, σ_dy))

The weighted mean shift (nm) of the emitters linked from each frame to the next, and what the localization
errors give for its σ, `1 / sqrt(Σ 1/(σ₁² + σ₂²))`, which grows where fewer emitters are linked. `gframes` are
absolute frames.
"""
function _linked_shifts(smld_connected::BasicSMLD)
    emitters = smld_connected.emitters
    n_frames = smld_connected.n_frames

    # Group emitters by track_id
    track_dict = Dict{Int, Vector{eltype(emitters)}}()
    for e in emitters
        e.track_id > 0 || continue
        if haskey(track_dict, e.track_id)
            push!(track_dict[e.track_id], e)
        else
            track_dict[e.track_id] = [e]
        end
    end

    # Collect weighted mean shift per (dataset, frame) transition
    # Accumulate: key = (dataset, frame) => (sum_wx, sum_wy, sum_w_x, sum_w_y, count)
    shift_accum = Dict{Tuple{Int, Int}, NTuple{5, Float64}}()

    for (_, track_locs) in track_dict
        sort!(track_locs, by = e -> (e.dataset, e.frame))
        for i in 1:(length(track_locs) - 1)
            e1, e2 = track_locs[i], track_locs[i + 1]
            e1.dataset == e2.dataset && e2.frame == e1.frame + 1 || continue

            dx = Float64(e2.x - e1.x)
            dy = Float64(e2.y - e1.y)
            vx = Float64(e1.σ_x^2 + e2.σ_x^2)
            vy = Float64(e1.σ_y^2 + e2.σ_y^2)
            (vx > 0 && vy > 0) || continue

            w_x, w_y = 1.0 / vx, 1.0 / vy
            key = (e1.dataset, e1.frame)
            if haskey(shift_accum, key)
                s = shift_accum[key]
                shift_accum[key] = (
                    s[1] + w_x * dx, s[2] + w_y * dy,
                    s[3] + w_x, s[4] + w_y, s[5] + 1.0,
                )
            else
                shift_accum[key] = (w_x * dx, w_y * dy, w_x, w_y, 1.0)
            end
        end
    end

    # Build per-dataset arrays with global frame numbering
    datasets = sort(unique(first.(keys(shift_accum))))

    # Per-dataset data: (global_frames, dx_nm, dy_nm, σ_dx_nm, σ_dy_nm)
    dataset_data = Dict{
        Int, NamedTuple{
            (:gframes, :dx, :dy, :σ_dx, :σ_dy),
            Tuple{
                Vector{Int}, Vector{Float64}, Vector{Float64},
                Vector{Float64}, Vector{Float64},
            },
        },
    }()

    for ds in datasets
        frames = Int[]
        dx_nm = Float64[]
        dy_nm = Float64[]
        σ_dx_nm = Float64[]
        σ_dy_nm = Float64[]
        for (key, s) in shift_accum
            key[1] == ds || continue
            # Global frame = (dataset-1) * n_frames + frame
            gframe = (ds - 1) * n_frames + key[2]
            push!(frames, gframe)
            push!(dx_nm, s[1] / s[3] * 1000)   # weighted mean, μm -> nm
            push!(dy_nm, s[2] / s[4] * 1000)
            push!(σ_dx_nm, 1000.0 / sqrt(s[3])) # σ of weighted mean
            push!(σ_dy_nm, 1000.0 / sqrt(s[4]))
        end
        perm = sortperm(frames)
        dataset_data[ds] = (
            gframes = frames[perm], dx = dx_nm[perm], dy = dy_nm[perm],
            σ_dx = σ_dx_nm[perm], σ_dy = σ_dy_nm[perm],
        )
    end
    return dataset_data
end

# Twice the σ of each shift, averaged over 51 frames: about 95 % of the shifts lie within it when localization errors alone
# cause them. It grows as molecules bleach. `k_scale` is the calibration's scale of the uncertainties of the fits.
_shift_limit(σ, k_scale) = [2 * k_scale * mean(view(σ, max(1, i - 25):min(length(σ), i + 25))) for i in eachindex(σ)]

"""
    _save_drift_jitter_plot(dir, smld_connected, k_scale)

Plot the mean shift of the linked emitters from each frame to the next, in x and in y, with the range that their
localization errors explain (`_shift_limit`).
"""
function _save_drift_jitter_plot(dir, smld_connected::BasicSMLD, k_scale)
    dataset_data = _linked_shifts(smld_connected)
    isempty(dataset_data) && return
    datasets = sort!(collect(keys(dataset_data)))

    colors = [:blue, :red, :green, :orange, :purple, :cyan, :magenta, :brown]

    fig = Figure(size = (900, 350))
    ax1 = Axis(
        fig[1, 1], xlabel = "Global Frame", ylabel = "DX (nm)",
        title = "Frame-to-Frame X Shift (jitter)"
    )
    ax2 = Axis(
        fig[1, 2], xlabel = "Global Frame", ylabel = "DY (nm)",
        title = "Frame-to-Frame Y Shift (jitter)"
    )

    for (di, ds) in enumerate(datasets)
        dd = dataset_data[ds]
        c = colors[mod1(di, length(colors))]
        for (ax, d, σ) in ((ax1, dd.dx, dd.σ_dx), (ax2, dd.dy, dd.σ_dy))
            lines!(ax, dd.gframes, d, color = (c, 0.5), linewidth = 0.5)
            for sign in (-1, 1)
                lines!(ax, dd.gframes, sign .* _shift_limit(σ, k_scale), color = :black, linewidth = 1.5, label = "± 2 σ of the localization errors")
            end
        end
    end
    axislegend(ax1, position = :rt, framevisible = false, labelsize = 10, unique = true)
    hlines!(ax1, [0], color = :black, linestyle = :dash, linewidth = 0.5)
    hlines!(ax2, [0], color = :black, linestyle = :dash, linewidth = 0.5)

    return save(joinpath(dir, "drift_jitter.png"), fig)
end
