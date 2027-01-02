"""
Analysis orchestrator: analyze() function and helpers.

The analyze() function is a fold over pipeline steps, threading state
through analyze() dispatch and collecting StepInfos. Step routing is
pure dispatch on config type — no isa checks in the loop.
"""

# ============================================================
# Log file support
# ============================================================

"""
    TeeLogger(loggers; file_logger=nothing)

Logger that forwards messages to multiple loggers.
Used internally to tee @info output to both console and log file.
The file sink records every admitted message; other sinks apply their own filters.
"""
struct TeeLogger <: Logging.AbstractLogger
    loggers::Vector{Logging.AbstractLogger}
    file_logger::Union{Logging.AbstractLogger, Nothing}
end

TeeLogger(loggers; file_logger = nothing) = TeeLogger(loggers, file_logger)

Logging.min_enabled_level(tl::TeeLogger) = minimum(Logging.min_enabled_level(l) for l in tl.loggers)

function Logging.shouldlog(tl::TeeLogger, level, _module, group, id)
    return any(Logging.shouldlog(l, level, _module, group, id) for l in tl.loggers)
end

function Logging.handle_message(tl::TeeLogger, level, message, _module, group, id, file, line; kwargs...)
    for l in tl.loggers
        if l === tl.file_logger || (level >= Logging.min_enabled_level(l) && Logging.shouldlog(l, level, _module, group, id))
            Logging.handle_message(l, level, message, _module, group, id, file, line; kwargs...)
        end
    end
    return
end

Logging.catch_exceptions(::TeeLogger) = true

"""
    FlushingLogger(logger, io)

Wraps `logger` and `flush(io)`s after every `handle_message`. `log.txt` is
normally only flushed in `_with_log_file`'s `finally`, so a crash mid-pipeline
(a killed process, an unhandled exception the `finally` never runs for cleanly
enough to flush before termination) can leave the file missing the tail of
what was actually logged. Delegating every other logger method to `logger`
keeps this a transparent wrapper.
"""
struct FlushingLogger{L <: Logging.AbstractLogger} <: Logging.AbstractLogger
    logger::L
    io::IO
end

Logging.min_enabled_level(fl::FlushingLogger) = Logging.min_enabled_level(fl.logger)
Logging.shouldlog(fl::FlushingLogger, args...) = Logging.shouldlog(fl.logger, args...)
Logging.catch_exceptions(fl::FlushingLogger) = Logging.catch_exceptions(fl.logger)

function Logging.handle_message(fl::FlushingLogger, args...; kwargs...)
    Logging.handle_message(fl.logger, args...; kwargs...)
    return flush(fl.io)
end

"""
    _with_log_file(f, outdir)

Run `f()` with @info output teed to `outdir/log.txt`.
If outdir is nothing, just runs f() directly.
"""
function _with_log_file(f, outdir)
    outdir === nothing && return f()

    logpath = joinpath(outdir, "log.txt")
    # Guard ONLY the log-file open (e.g. outdir not writable): on failure, fall back to
    # running the pipeline once with no file logging. The pipeline call must NOT sit
    # inside this catch — otherwise an IOError raised deep in a step would be caught
    # here and silently re-run the entire (expensive) pipeline.
    io = try
        open(logpath, "w")
    catch err
        err isa Union{Base.IOError, SystemError} || rethrow()
        @warn "Could not open log file; continuing without file logging" logpath exception = (err, catch_backtrace())
        return f()
    end

    return try
        println(io, "=== SMLMAnalysis $(Dates.now()) ===")
        flush(io)
        file_logger = FlushingLogger(Logging.SimpleLogger(io, Logging.Info), io)
        tee = TeeLogger(Logging.AbstractLogger[Logging.current_logger(), file_logger]; file_logger = file_logger)
        Logging.with_logger(tee) do
            f()
        end
    finally
        flush(io)
        close(io)
    end
end

# ============================================================
# Data normalization helpers
# ============================================================

"""Normalize input data to Vector{AbstractArray{<:Real,3}} for uniform processing."""
function _normalize_data(data::Vector{<:AbstractArray{<:Real, 3}})
    return data
end

function _normalize_data(data::AbstractArray{<:Real, 3})
    return [data]
end

# The images of two views that two cameras took.
_normalize_data(data::Union{_ImagePair, _StackPair}) = map(_normalize_data, data)

# Fallback: anything else (e.g. a file path String, mistaking this for the
# file-based DetectFitConfig path) gets a message naming what IS accepted,
# instead of the bare MethodError multiple dispatch would otherwise give.
function _normalize_data(data)
    throw(
        ArgumentError(
            "analyze(data, config::AnalysisConfig): data must be a Vector{<:AbstractArray{<:Real,3}} " *
                "or an AbstractArray{<:Real,3} (or `nothing` for a file-based DetectFitConfig pipeline); " *
                "got $(typeof(data))$(_pixel_type_hint(data))"
        )
    )
end

# Images whose pixels are not numbers. The gray values TiffImages returns for one count per pixel come
# with the way to get the counts back; a color image, or a pixel of an unknown type, has none.
_pixel_type_hint(data) = ""
_pixel_type_hint(data::Vector{<:AbstractArray{<:Any, 3}}) = isempty(data) ? "" : _pixel_type_hint(first(data))
function _pixel_type_hint(data::AbstractArray{T, 3}) where {T}
    T <: Real && return ""
    counts = get(_GRAY_COUNTS, T, nothing)
    return "; its pixels are not of a known number type" *
        (counts === nothing ? "" : ". For a TIFF opened with TiffImages, $(_tiff_counts(counts)) gives the counts")
end

"""Apply ROI cropping to data."""
function _apply_roi(data::Vector{<:AbstractArray{<:Real, 3}}, roi)
    return [crop_images(img, roi.x, roi.y) for img in data]
end

function _apply_roi(data::AbstractArray{<:Real, 3}, roi)
    return crop_images(data, roi.x, roi.y)
end

# ============================================================
# Step preparation (dispatch-based camera injection)
# ============================================================

"""Pre-dispatch hook: inject pipeline-level config into step configs."""
_prepare_step(cfg::SMLMCore.AbstractSMLMConfig, ::SMLMCore.AbstractCamera) = cfg
_prepare_step(cfg::DetectFitConfig, camera::SMLMCore.AbstractCamera) = _inject_camera(cfg, camera)

# ============================================================
# Primary interface: analyze(data, config::AnalysisConfig)
# ============================================================

"""
    analyze(data, config::AnalysisConfig) -> (AnalysisResult, AnalysisInfo)

Run SMLM analysis pipeline defined by config.

Returns a tuple of (AnalysisResult, AnalysisInfo) following the JuliaSMLM tuple-pattern.

# Arguments
- `data`: Image data - one of:
  - `Vector{AbstractArray{<:Real,3}}`: Multiple datasets (primary path)
  - `AbstractArray{<:Real,3}`: Single dataset
  - a pair of either, when each of two views has a camera of its own (see [`TwoViewConfig`](@ref))

  Each array is `(ny, nx, frames)`, `[y, x]` then frame, and the camera's per-pixel
  maps are `(ny, nx)` (lab image layout, decision 0040; SMLMDocs
  [`pixels.md`](https://JuliaSMLM.github.io/SMLMDocs.jl/dev/pixels/)).
- `config`: AnalysisConfig with camera, steps, and output settings

# Example
```julia
config = AnalysisConfig(
    camera = cam,
    steps = [
        DetectFitConfig(boxer=BoxerConfig(boxsize = 7, psf_sigma = 0.135, min_photons = 200)),
        FilterConfig(psf_sigma=:single, precision=(0.0, 0.05)),
        FrameConnectConfig(max_frame_gap=5),
        DriftConfig(degree=3, dataset_mode=:continuous, chunk_frames=2500),
        RenderConfig(zoom=20, colormap=:inferno),
    ],
    outdir = "output/",
)
(result, info) = analyze(image_stacks, config)
result.smld                          # Final SMLD
stepinfo(info, :detectfit).info      # DetectFit step info
stepinfo(info, :driftcorrect).info   # Drift step info
```
"""
function analyze(data, config::AnalysisConfig)
    camera = config.camera

    # Apply ROI if specified
    if config.roi !== nothing
        # Only the pipeline camera is cropped; a step-level camera would keep full-frame
        # pixel edges (offset localizations, sCMOS maps read from the wrong pixels).
        any(s -> s isa DetectFitConfig && s.camera !== nothing, config.steps) &&
            throw(ArgumentError("roi crops the pipeline camera, but DetectFitConfig has its own camera that would not be cropped; set camera on AnalysisConfig instead"))
        any(s -> s isa DetectFitConfig && s.views !== nothing, config.steps) &&
            throw(ArgumentError("roi crops one image, and DetectFitConfig has two views; give smaller regions in TwoViewConfig instead"))
        data = _apply_roi(data, config.roi)
        camera = crop_camera(camera, config.roi.x, config.roi.y)
    end

    return _run_pipeline(_normalize_data(data), config.steps, camera, config.outdir, config.verbose, config.checkpoint; roi = config.roi)
end

"""
    analyze(data, steps::AbstractSMLMConfig...; camera, kwargs...) -> (AnalysisResult, AnalysisInfo)

Convenience varargs form. Builds AnalysisConfig from positional step configs and keyword arguments.

# Example
```julia
(result, info) = analyze(image_stacks,
    DetectFitConfig(boxer=BoxerConfig(boxsize = 7, psf_sigma = 0.135, min_photons = 200)),
    FilterConfig(psf_sigma=:single, precision=(0.0, 0.05)),
    FrameConnectConfig(max_frame_gap=5),
    DriftConfig(degree=3, dataset_mode=:continuous, chunk_frames=2500);
    camera=cam, outdir="output/")
```
"""
function analyze(
        data, steps::SMLMCore.AbstractSMLMConfig...;
        camera::Union{SMLMCore.AbstractCamera, Nothing} = nothing,
        roi = nothing,
        kwargs...
    )
    if camera === nothing
        length(steps) == 1 || throw(UndefKeywordError(:camera))
        # One step without a camera is a step with no analyze method for its input; the
        # pipeline loop also calls analyze(state, step) this way.
        images = data isa Union{AbstractArray{<:Real, 3}, Vector{<:AbstractArray{<:Real, 3}}}
        hint = images ? "; it works on localizations, so DetectFitConfig comes first" : _pixel_type_hint(data)
        throw(ArgumentError("no analyze method takes a $(typeof(data)) with $(nameof(typeof(only(steps))))$hint"))
    end
    config = AnalysisConfig(steps...; camera = camera, roi = roi, kwargs...)
    return analyze(data, config)
end

# ============================================================
# File-based analyze (DetectFitConfig with path/paths)
# ============================================================

"""
    analyze(config::AnalysisConfig) -> (AnalysisResult, AnalysisInfo)

Run analysis from file paths specified in DetectFitConfig.
No image data argument needed - data is loaded from files.

# Example
```julia
config = AnalysisConfig(
    camera = cam,
    steps = [
        DetectFitConfig(path="data.h5", boxer=BoxerConfig(...)),
        FilterConfig(psf_sigma=:single, precision=(0.0, 0.05)),
    ],
    outdir = "output/",
)
(result, info) = analyze(config)
```
"""
function analyze(config::AnalysisConfig)
    # The data path (analyze(data, config)) crops both images and camera to the ROI
    # before fitting. The file path loads images inside detectfit and never sees the
    # ROI, so silently returning full-frame coordinates would contradict the config.
    # Reject the combination rather than mislead. (To crop file-based data, load it
    # and call analyze(images, config), or restrict via DetectFitConfig.)
    config.roi === nothing || throw(
        ArgumentError(
            "AnalysisConfig.roi is not supported for file-based analyze(config): the ROI " *
                "crop is not applied when images are loaded from disk, so coordinates would be " *
                "full-frame despite the ROI. Load the images and use analyze(images, config) to " *
                "apply the crop, or remove the roi."
        )
    )
    return _run_pipeline(nothing, config.steps, config.camera, config.outdir, config.verbose, config.checkpoint; roi = config.roi)
end

# Allow analyze(nothing, config) so multi-target can pass nothing for file-based channels
analyze(::Nothing, config::AnalysisConfig) = analyze(config)

# ============================================================
# Final SMLD step locator (for Checkpoint.END mode)
# ============================================================

"""
    _find_final_smld_step(steps) -> Int

Walk steps in reverse and return the 1-based index of the last step that may
write an SMLD checkpoint. Returns 0 if none is found. The built-in pass-through
steps (rendering, cluster statistics, multi-target steps) write none, so the
last writer before them keeps the checkpoint. Any other config counts as a
writer, including a user-defined step: under `Checkpoint.END` it receives
`Checkpoint.ALL` when it is the last such step (see Extending the Pipeline). If
it saves nothing into the run's `outdir`, `_run_pipeline` saves its output as
`smld.h5` in its step directory (`_save_final_checkpoint`).

Used by `_run_pipeline` to translate `Checkpoint.END` into a per-step
"this is the final, save it" decision.
"""
_produces_smld(::SMLMCore.AbstractSMLMConfig) = true
_produces_smld(::SMLMRender.RenderConfig) = false
_produces_smld(::SMLMClustering.AbstractStatisticsConfig) = false
_produces_smld(::AbstractMultiTargetStep) = false

function _find_final_smld_step(steps::Vector{SMLMCore.AbstractSMLMConfig})
    for i in length(steps):-1:1
        _produces_smld(steps[i]) && return i
    end
    return 0
end

"""
    _save_final_checkpoint(smld, dir, step_number, cfg, verbose) -> Union{String, Nothing}

Under `Checkpoint.END`, save the output of the final checkpoint-writing step as
`smld.h5` in its step directory, for a step that saved nothing into the run's folder
itself. A failed save warns and returns `nothing` rather than failing a run whose
steps all completed. Returns the path written otherwise.
"""
function _save_final_checkpoint(smld::SMLMCore.BasicSMLD, dir::String, step_number::Int, cfg, v::Int)
    path = try
        _save_step_smld(dir, smld)
    catch err
        @warn "Checkpoint.END: step $step_number ($(step_name(cfg))) saved no checkpoint, and saving its output failed" dir exception = err
        return nothing
    end
    v >= Verbosity.PROGRESS && @info "Checkpoint.END: step $step_number ($(step_name(cfg))) saved no checkpoint; the pipeline saved its output to $path"
    return path
end

# ============================================================
# Files of an earlier run in the output folder
# ============================================================

# The files in the step folders `NN_name` of `dirs`, by their path from `outdir`, with their time and size, which change
# when a file is written again. (The number of a file does not serve: some network drives make up a new one at will.)
const _FoundFiles = Dict{String, Tuple{Float64, Int}}
function _step_files(outdir::String, dirs = (outdir,))
    files = _FoundFiles()
    for dir in dirs, folder in (isdir(dir) ? readdir(dir; join = true) : String[])
        occursin(r"^\d\d+_", basename(folder)) && isdir(folder) || continue
        for (root, _, names) in walkdir(folder; onerror = Returns(nothing)), name in names
            startswith(name, '.') && continue
            s = stat(joinpath(root, name))
            files[relpath(joinpath(root, name), outdir)] = (s.mtime, s.size)
        end
    end
    return files
end

# What `f` gives, or `default` when a folder cannot be read: looking for old files must not cost anyone a run.
function _or_default(f, default)
    return try
        f()
    catch err
        err isa InterruptException && rethrow()
        default
    end
end

# Which of the files found `before` the run are still there as they were, localizations first; warns when there are any.
# A run leaves them that has fewer steps, a lower `checkpoint` or `verbose`, or that fails. Nothing is deleted.
function _warn_leftover_files(outdir::String, before, after)
    left = sort!([f for (f, s) in before if get(after, f, nothing) == s]; by = f -> (!startswith(basename(f), "smld"), f))
    isempty(left) && return left
    shown = join(first(left, 5), ", ") * (length(left) > 5 ? " and $(length(left) - 5) more" : "")
    @warn "outdir holds files that were in its step folders before this run, which did not write them: $shown. They may not belong " *
        "to its results. Nothing was deleted; a folder of its own for each run keeps them apart." outdir
    return left
end

# ============================================================
# Pipeline loop (pure dispatch, no isa routing)
# ============================================================

"""
    _run_pipeline(initial_state, steps, camera, outdir, verbose)

Internal pipeline executor. Folds `analyze()` dispatch over the steps vector,
threading state through each step. Step routing is determined entirely by
Julia's method dispatch on `(state_type, config_type)`.

Wrong step ordering throws an `ArgumentError` that names the input and the step, e.g.
FilterConfig before DetectFitConfig: "no analyze method takes a Vector{...} with FilterConfig".
"""
function _run_pipeline(
        initial_state, steps::Vector{SMLMCore.AbstractSMLMConfig},
        camera::SMLMCore.AbstractCamera,
        outdir::Union{String, Nothing}, v::Int,
        cp_level::Int = Checkpoint.EXPENSIVE;
        roi = nothing
    )
    # AnalysisConfig already validates verbose/checkpoint at construction, but
    # _run_pipeline is itself callable directly (bypassing AnalysisConfig), so
    # re-validate here rather than let an out-of-range level misbehave silently
    # deep in a step's `if verbose >= Verbosity.X` checks.
    _validate_verbose(v)
    _validate_checkpoint(cp_level)

    t_start = time_ns()
    step_files() = _or_default(() -> _step_files(outdir), _FoundFiles())
    files_before = outdir === nothing ? nothing : step_files()
    if outdir !== nothing
        mkpath(outdir)
        _write_unfinished_summary(outdir, String[])
        # Write orchestration-level config up-front, so provenance survives a mid-pipeline failure.
        _save_pipeline_config!(outdir, steps, camera, roi, v, cp_level)
    end

    # For Checkpoint.END: locate the last step that may write a checkpoint. That
    # step keeps its own filename and any accompanying data (e.g. the drift model),
    # even when rendering or statistics steps follow it.
    final_smld_idx = _find_final_smld_step(steps)

    step_infos = StepInfo[]
    state = initial_state
    last_smld = nothing
    leftover = String[]
    finished = false

    _with_log_file(outdir) do
        try
            for (i, cfg) in enumerate(steps)
                cfg = _prepare_step(cfg, camera)

                # END-mode translation: only the final SMLD-producing step gets ALL,
                # everything else gets NONE. Other levels pass through unchanged.
                cp = if cp_level == Checkpoint.END
                    i == final_smld_idx ? Checkpoint.ALL : Checkpoint.NONE
                else
                    cp_level
                end

                run_step() = analyze(
                    state, cfg;
                    outdir = outdir, step_number = i, verbose = v, checkpoint = cp
                )

                # END-mode guarantee: if the final writer saves nothing into the run's
                # folder (a user-defined step that never calls save_smld there), the
                # pipeline saves that step's output itself, as smld.h5 in its folder.
                watch = cp_level == Checkpoint.END && i == final_smld_idx && outdir !== nothing
                if watch
                    recorder = _CheckpointRecorder(outdir)
                    (state, step_info) = with(run_step, _CHECKPOINT_RECORDERS => (_CHECKPOINT_RECORDERS[]..., recorder))
                    if !recorder.saved[] && state isa SMLMCore.BasicSMLD
                        _save_final_checkpoint(state, step_outdir(outdir, i, cfg), i, cfg, v)
                    end
                else
                    (state, step_info) = run_step()
                end

                push!(step_infos, step_info)

                # Track last SMLD for result construction
                if state isa SMLMCore.BasicSMLD
                    last_smld = state
                end
            end
            finished = true
        finally
            if outdir !== nothing
                leftover = _warn_leftover_files(outdir, files_before, step_files())
                finished || _or_default(() -> _write_unfinished_summary(outdir, leftover), nothing)
            end
        end
    end

    # Build result
    last_smld === nothing && error("Pipeline produced no SMLD. Did you include a DetectFitConfig step?")

    smld_connected = nothing
    drift_model = nothing
    for si in step_infos
        if si.info isa SMLMFrameConnection.FrameConnectInfo
            smld_connected = si.info.connected
        end
        if si.config isa SMLMDriftCorrection.DriftConfig && si.info !== nothing
            drift_model = si.info.model
        end
    end
    result = AnalysisResult(last_smld, smld_connected, drift_model)

    elapsed_s = (time_ns() - t_start) / 1.0e9
    info = AnalysisInfo(elapsed_s, step_infos)

    if outdir !== nothing
        _write_summary(outdir, step_infos, last_smld, leftover)
    end

    v >= Verbosity.PROGRESS && @info "Pipeline complete: $(length(last_smld.emitters)) localizations ($(round(elapsed_s, digits = 2))s)"

    return (result, info)
end

# ============================================================
# Pipeline config provenance
# ============================================================

"""
    _save_pipeline_config!(dir, steps, camera, roi, verbose, checkpoint)

Write the orchestration-level `AnalysisConfig` to `dir/config.toml`.

Mirrors the per-step `_save_config!` (which writes each step's config into its
own subdir) but captures what those don't: the camera, the global ROI crop,
verbosity, checkpoint level, and a manifest of the step sequence.
"""
function _save_pipeline_config!(
        dir::String, steps, camera::SMLMCore.AbstractCamera,
        roi, verbose::Int, checkpoint::Int
    )
    filepath = joinpath(dir, "config.toml")
    return open(filepath, "w") do io
        println(io, "# AnalysisConfig")
        println(io, "type = \"AnalysisConfig\"")
        println(io, "verbose = $verbose")
        println(io, "checkpoint = $checkpoint")

        _write_camera!(io, camera)

        if roi !== nothing
            println(io, "\n[roi]")
            println(io, "x = [$(first(roi.x)), $(last(roi.x))]")
            println(io, "y = [$(first(roi.y)), $(last(roi.y))]")
        end

        # Step manifest: number, type, and the subdir holding the full config.
        for (i, cfg) in enumerate(steps)
            println(io, "\n[[steps]]")
            println(io, "number = $i")
            println(io, "type = \"$(nameof(typeof(cfg)))\"")
            println(io, "dir = \"$(lpad(i, 2, '0'))_$(step_name(cfg))\"")
        end
    end
end

"""
    _write_camera!(io, cam)

Write a compact `[camera]` provenance block: type, pixel grid dimensions, and
pixel size derived from the edge vectors (rather than dumping the full edges).
sCMOS calibration fields are written as scalars, or as the shape and the median if maps.
"""
function _write_camera!(io::IO, cam::SMLMCore.AbstractCamera)
    println(io, "\n[camera]")
    println(io, "type = \"$(nameof(typeof(cam)))\"")
    if hasproperty(cam, :pixel_edges_x) && hasproperty(cam, :pixel_edges_y)
        ex, ey = cam.pixel_edges_x, cam.pixel_edges_y
        println(io, "n_pixels_x = $(length(ex) - 1)")
        println(io, "n_pixels_y = $(length(ey) - 1)")
        length(ex) >= 2 && println(io, "pixel_size_x = $(ex[2] - ex[1])")
        length(ey) >= 2 && println(io, "pixel_size_y = $(ey[2] - ey[1])")
    end
    # sCMOS calibration: scalar -> value, matrix -> shape summary
    for f in (:offset, :gain, :readnoise, :qe)
        hasproperty(cam, f) || continue
        v = getproperty(cam, f)
        if v isa Number
            println(io, "$f = $v")
        elseif v isa AbstractMatrix
            println(io, "$f = \"matrix($(size(v, 1))x$(size(v, 2)))\"")
            println(io, "$(f)_median = $(_toml_value(convert(float(eltype(v)), _usual_value(v))))")
        end
    end
    return
end

# ============================================================
# Pipeline summary
# ============================================================

function _write_summary(outdir::String, step_infos::Vector{StepInfo}, smld, leftover = String[])
    filepath = joinpath(outdir, "summary.md")
    return open(filepath, "w") do io
        println(io, "# Analysis Summary\n")
        println(io, "Generated: $(Dates.now())")
        println(io, "")

        total_time = sum(s.elapsed_s for s in step_infos)
        println(io, "## Pipeline")
        println(io, "")
        println(io, "| Step | Name | Time | Result |")
        println(io, "|------|------|------|--------|")

        for s in step_infos
            result_str = if haskey(s.summary, :n_rois)
                "$(s.summary[:n_rois]) ROIs"
            elseif haskey(s.summary, :n_fits)
                "$(s.summary[:n_fits]) fits"
            elseif haskey(s.summary, :n_after) && haskey(s.summary, :n_before)
                "$(s.summary[:n_after])/$(s.summary[:n_before])"
            elseif haskey(s.summary, :compression)
                "$(s.summary[:compression])x compression"
            elseif haskey(s.summary, :max_drift_nm)
                "$(s.summary[:max_drift_nm])nm max drift"
            elseif haskey(s.summary, :strategy)
                "$(s.summary[:strategy])"
            else
                ""
            end
            println(io, "| $(s.number) | $(s.name) | $(round(s.elapsed_s, digits = 2))s | $result_str |")
        end

        println(io, "")
        println(io, "**Total time**: $(round(total_time, digits = 2))s")

        if smld !== nothing
            println(io, "")
            println(io, "**Final**: $(length(smld.emitters)) localizations")
        end

        _write_leftover(io, leftover)
    end
end

# In place of the summary of an earlier run until this one has its own.
function _write_unfinished_summary(outdir::String, leftover)
    return open(joinpath(outdir, "summary.md"), "w") do io
        println(io, "# Analysis Summary\n")
        println(io, "The run started $(Dates.now()) has not finished. `log.txt` says how far it came.")
        _write_leftover(io, leftover)
    end
end

function _write_leftover(io::IO, files)
    isempty(files) && return
    println(io, "\n## Files from before this run\n")
    println(io, "These were in the step folders before, and this run did not write them. They may not belong to its results.\n")
    return foreach(f -> println(io, "- `$f`"), files)
end
