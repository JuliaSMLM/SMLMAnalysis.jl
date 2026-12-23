using SMLMAnalysis
using Random
using Test

# What `BoxerConfig(psf_sigma, min_photons)` means, as docs/src/steps/detectfit.md states it.
# SMLMBoxer 0.3 fails the first testset: there a spot needed about 1.19 times `min_photons`.
const SIGMA = 0.13                          # µm: 1.3 pixels
const CAMERA = IdealCamera(64, 64, 0.1)
_boxer(photons) = BoxerConfig(boxsize = 9, psf_sigma = SIGMA, min_photons = photons, backend = :cpu)
function _spots(images, boxer)
    (rois, _) = SMLMAnalysis.SMLMBoxer.getboxes(images, CAMERA, boxer)
    return Set(zip(rois.x_corners, rois.y_corners, rois.frame_indices))
end

@testset "min_photons is the photon count of a centered spot that is just detected" begin
    # Noise-free frames, one spot each, at the center of pixel (32, 32)
    center = 31.5 * 0.1
    images(photons) = SMLMAnalysis.gen_images(
        SMLMAnalysis.BasicSMLD(
            [SMLMAnalysis.Emitter2DFit{Float64}(center, center, photons, 0.0, 0.01, 0.01, 1.0, 1.0)],
            CAMERA, 1, 1
        ),
        SMLMAnalysis.MicroscopePSFs.GaussianPSF(SIGMA); bg = 10.0, sampling = 8
    )[1]
    for min_photons in (300.0, 1000.0)
        @test length(_spots(images(1.02 * min_photons), _boxer(min_photons))) == 1
        @test isempty(_spots(images(0.98 * min_photons), _boxer(min_photons)))
    end
end

@testset "against the threshold of SMLMBoxer 0.3" begin
    Random.seed!(42)
    (_, sim) = SMLMAnalysis.simulate(
        SMLMAnalysis.StaticSMLMConfig(density = 3.0, σ_psf = SIGMA, nframes = 200, ndatasets = 1);
        pattern = SMLMAnalysis.Nmer2D(n = 8, d = 0.1),
        molecule = SMLMAnalysis.GenericFluor(photons = 5.0e4, k_off = 20.0, k_on = 0.05),
        camera = CAMERA
    )
    (images, _) = SMLMAnalysis.gen_images(
        sim.smld_model, SMLMAnalysis.MicroscopePSFs.GaussianPSF(SIGMA);
        bg = 10.0, poisson_noise = true
    )
    # 0.3's rule, written with the direct settings: the blurred spot's peak times 0.65
    s = SIGMA / 0.1
    old = _spots(
        images, BoxerConfig(
            boxsize = 9, sigma_small = s, sigma_large = 2s,
            minval = 0.65 * 300 / (4π * s^2), backend = :cpu
        )
    )
    @test length(old) > 200
    same_setting = _spots(images, _boxer(300.0))
    @test old ⊆ same_setting
    @test 1.01 < length(same_setting) / length(old) < 1.1
    raised = _spots(images, _boxer(1.19 * 300))
    @test length(symdiff(raised, old)) <= 0.01 * length(old)
end
