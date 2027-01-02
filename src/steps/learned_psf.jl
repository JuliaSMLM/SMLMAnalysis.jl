# ============================================================
# A learned PSF from a file: the model that the fit uses
# ============================================================

# Models that hold a PSF as a table.
const _TabulatedModel = Union{GaussMLE.SplinePSFModel, GaussMLE.JointSplinePSFModel}

# The type's full name holds that of every array in it; the short one says it all.
_model_name(model) = typeof(model)
_model_name(model::_TabulatedModel) = nameof(typeof(model))

# A model that nobody chose: the default of DetectFitConfig, or of a GaussMLEConfig made for its other settings.
_is_default_model(model) = model == GaussianXYNBS() || model == GaussMLEConfig().psf_model

"""
    _resolve_psf(cfg::DetectFitConfig, camera) -> DetectFitConfig

With `cfg.psf_file`, a copy of `cfg` whose fitter holds the PSF of that file at the camera's pixel size: a
`GaussMLE.SplinePSFModel` for one PSF and a `GaussMLE.JointSplinePSFModel` for the PSFs of two views. Without it, `cfg`.
Either way the model and `cfg.views` must agree, which an `ArgumentError` says.

Both entry points of `detectfit` call this once, before the first image is read.
"""
function _resolve_psf(cfg::DetectFitConfig, camera::SMLMCore.AbstractCamera)
    if cfg.psf_file !== nothing
        _is_default_model(cfg.fitter.psf_model) || throw(
            ArgumentError(
                "DetectFitConfig: psf_file is the PSF to fit with, and fitter.psf_model, $(_model_name(cfg.fitter.psf_model)), is another one. Give one of them."
            )
        )
        model = _model_from_file(cfg.psf_file, cfg.psf_z_range, cfg.views !== nothing, camera)
        fitter = _with_model(cfg.fitter, model)
        cfg = DetectFitConfig(; (f => getfield(cfg, f) for f in fieldnames(DetectFitConfig) if f != :fitter)..., fitter)
    end
    two = cfg.fitter.psf_model isa GaussMLE.JointSplinePSFModel
    two && cfg.views === nothing && throw(
        ArgumentError("DetectFitConfig: the PSF model is one for two views, but views is not set. Say where the views are with views = TwoViewConfig(...).")
    )
    !two && cfg.views !== nothing && throw(
        ArgumentError(
            "DetectFitConfig: views needs the PSFs of two views and the registration between them: give psf_file, a file with a two-channel " *
                "MultiChannelPSF, or a JointSplinePSFModel as fitter.psf_model. The model is $(_model_name(cfg.fitter.psf_model))."
        )
    )
    return cfg
end

# The fitter with another PSF model. Its limits belong to the old model, except when somebody set them.
_with_model(f::GaussMLEConfig, psf_model) = GaussMLEConfig(; (k => getfield(f, k) for k in fieldnames(GaussMLEConfig) if k != :psf_model)..., psf_model)

function _model_from_file(file, z_range, two_views::Bool, camera)
    isfile(file) || throw(ArgumentError("DetectFitConfig: psf_file $(repr(file)) does not exist"))
    psf = MicroscopePSFs.load_psf(file)
    pixel_size = (camera.pixel_edges_x[2] - camera.pixel_edges_x[1], camera.pixel_edges_y[2] - camera.pixel_edges_y[1])
    options = z_range === nothing ? (; pixel_size) : (; pixel_size, z_range)
    if psf isa MicroscopePSFs.MultiChannelPSF
        n = length(psf.channels)
        two_views || throw(
            ArgumentError("DetectFitConfig: psf_file $(repr(file)) holds the PSFs of $n views. Say where the views are with views = TwoViewConfig(...).")
        )
        return GaussMLE.JointSplinePSFModel(psf; options...)
    end
    two_views && throw(
        ArgumentError("DetectFitConfig: views needs a psf_file with the PSFs of two views and the registration between them, but $(repr(file)) holds one PSF.")
    )
    psf isa MicroscopePSFs.SplinePSF && psf.z_range !== nothing || throw(
        ArgumentError(
            "DetectFitConfig: psf_file must hold a 3D SplinePSF, as PSFLearning saves it, or a MultiChannelPSF of two, but $(repr(file)) holds a " *
                "$(psf isa MicroscopePSFs.SplinePSF ? "2D SplinePSF" : string(nameof(typeof(psf))))."
        )
    )
    return GaussMLE.SplinePSFModel(psf; options...)
end

# What config.toml records of a model that holds a table: its numbers, not the table.
function _write_config_fields!(io::IO, model::_TabulatedModel; section::String = "", table_prefix::String = "")
    numbers(v) = v isa Union{Number, Symbol, AbstractString} || (v isa Union{Tuple, AbstractVector} && length(v) <= 6 && all(x -> x isa Number, v))
    for f in fieldnames(typeof(model))
        v = getfield(model, f)
        if f === :registration
            println(io, "registration = $(_toml_value([collect(row) for row in eachrow(v)]))")
        elseif numbers(v) && !(model isa GaussMLE.JointSplinePSFModel && f === :t_px)      # t_px is set for each fit
            println(io, "$(_toml_key(f)) = $(_toml_value(v))")
        end
    end
    return
end
