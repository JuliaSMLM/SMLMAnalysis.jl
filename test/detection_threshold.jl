using SMLMAnalysis
using Random
using Test

# What `BoxerConfig(psf_sigma, min_photons)` means, as docs/src/steps/detectfit.md states it.
# SMLMBoxer 0.3 fails the first testset: there a spot needed about 1.19 times `min_photons`.
const SIGMA = 0.13                          # µm: 1.3 pixels
const CAMERA = IdealCamera(64, 64, 0.1)
_boxer(photons) = BoxerConfig(boxsize = 9, psf_sigma = SIGMA, min_photons = photons, backend = :cpu)
function _spots(images, boxer, camera = CAMERA)
    (rois, _) = SMLMAnalysis.SMLMBoxer.getboxes(images, camera, boxer)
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

@testset "the threshold in units of the noise" begin
    SA = SMLMAnalysis
    fits(bg) = [SA.Emitter2DFit{Float64}(3.0, 3.0, 1000.0, bg, 0.01, 0.01, 1.0, 1.0) for _ in 1:3]
    t = SA._threshold_over_noise(_boxer(500.0), CAMERA, fits(50.0))
    @test t.good ≈ 20 * 1.3 * sqrt(50) rtol = 0.01                 # the rule of the guide
    @test t.times ≈ 5 * 500 / t.good
    # Photons before the quantum efficiency, background and read noise in photoelectrons
    scmos = SCMOSCamera(64, 64, 0.1, 2.0; offset = 100.0, gain = 0.5, qe = 0.5)
    @test SA._threshold_over_noise(_boxer(500.0), scmos, fits(46.0)).good ≈ 2 * t.good
    # Dead pixels do not count
    with_dead(value, n, mark) = (map = fill(value, 64, 64); map[1:n] .= mark; map)
    for (readnoise, qe) in ((with_dead(2.0, 1, NaN), with_dead(0.5, 1, NaN)), (with_dead(2.0, 1, Inf), with_dead(0.5, 4000, 0.0)))
        camera = SCMOSCamera(64, 64, 0.1, readnoise; offset = 100.0, gain = 0.5, qe)
        @test SA._threshold_over_noise(_boxer(500.0), camera, fits(46.0)).good ≈ 2 * t.good
    end
    @test SA._threshold_over_noise(_boxer(500.0), SCMOSCamera(64, 64, 0.1, 2.0; qe = zeros(64, 64)), fits(46.0)) === nothing
    # A threshold not set in photons, and nothing to measure the background on
    @test SA._threshold_over_noise(BoxerConfig(boxsize = 9, minval = 5.0), CAMERA, fits(50.0)) === nothing
    @test SA._threshold_over_noise(_boxer(500.0), CAMERA, fits(50.0)[1:0]) === nothing

    # The filter's noise is what the rule takes it for: detections in images of background alone
    Random.seed!(5)
    empty_images = Float64.(SA.SMLMSim.poisson_noise(fill(50.0, 64, 64, 200)))
    @test length(_spots(empty_images, _boxer(t.good))) < 3.0e-5 * length(empty_images)
    found = length(_spots(empty_images, _boxer(0.6 * t.good)))     # 3 times: a smooth random field has 0.0010 such maxima per pixel
    @test 0.5 < found / (0.001 * length(empty_images)) < 2

    # The same for an sCMOS camera, where leaving out read noise and quantum efficiency gives a threshold at 3.2 times the noise
    scmos = SCMOSCamera(64, 64, 0.1, 1.6; offset = 100.0, gain = 0.46, qe = 0.72)
    counts = (SA.SMLMSim.poisson_noise(fill(10.0, 64, 64, 200)) .+ 1.6 .* randn(64, 64, 200)) ./ 0.46 .+ 100.0
    good = SA._threshold_over_noise(_boxer(500.0), scmos, fits(10.0)).good
    @test good ≈ 20 * 1.3 * sqrt(10 + 1.6^2) / 0.72 rtol = 0.01
    @test length(_spots(counts, _boxer(good), scmos)) < 3.0e-5 * length(counts)
    @test length(_spots(counts, _boxer(20 * 1.3 * sqrt(10)), scmos)) > 2.0e-4 * length(counts)

    # Few photons per pixel: 5 times the noise would be 8 photons, and lets 300 false detections per million pixels in
    dark = Float64.(SA.SMLMSim.poisson_noise(fill(0.1, 64, 64, 200)))
    @test SA._threshold_over_noise(_boxer(500.0), CAMERA, fits(0.1)).good == 40
    @test length(_spots(dark, _boxer(40.0))) < 3.0e-5 * length(dark)

    # Said in the report, and in the log when the threshold is far off
    images = SA.gen_images(
        SA.BasicSMLD([SA.Emitter2DFit{Float64}(1.0 + 4rand(), 1.0 + 4rand(), 2000.0, 0.0, 0.0, 0.0, 0.0, 0.0; frame) for frame in 1:60], CAMERA, 60, 1),
        SA.MicroscopePSFs.GaussianPSF(SIGMA); bg = 10.0, poisson_noise = true
    )[1]
    fitter = GaussMLEConfig(psf_model = GaussianXYNBS(), backend = :cpu)
    mktempdir() do dir
        @test_logs (:info, r"detection threshold: \d+(\.0)? times the noise .* Dimmer molecules are lost") match_mode = :any analyze(
            images, DetectFitConfig(camera = CAMERA, boxer = _boxer(500.0), fitter = fitter); outdir = dir, step_number = 1
        )
        stats = only(joinpath(root, f) for (root, _, fs) in walkdir(dir) for f in fs if f == "stats.md")
        @test occursin(r"- detection threshold: .* a good value is min_photons = (8\d|7\d)", read(stats, String))
    end
end

@testset "a dead camera pixel is left out, however it is marked" begin
    # One molecule in each frame, and a dead pixel beside its center. Taken for a pixel without light, it pulls the
    # positions about 13 nm away.
    SA = SMLMAnalysis
    x, y, n = 1.63, 1.58, 200
    molecules = [SA.Emitter2DFit{Float64}(x, y, 1500.0, 0.0, 0.01, 0.01, 1.0, 1.0; frame) for frame in 1:n]
    (light, _) = SA.gen_images(SA.BasicSMLD(molecules, IdealCamera(32, 32, 0.1), n, 1), SA.MicroscopePSFs.GaussianPSF(SIGMA); bg = 10.0, sampling = 4)
    Random.seed!(4)
    counts = Float32.(SA.SMLMSim.poisson_noise(0.8 .* light) ./ 0.5 .+ 100)
    row, column = 16, 18
    marked(map, mark) = (map = fill(map, 32, 32); map[row, column] = mark; map)
    maps = (; offset = 100.0, gain = 0.5, readnoise = 1.5, qe = 0.8)
    function bias(marks; reads = 100, verbose = Verbosity.STANDARD)
        counts[row, column, :] .= reads
        m = merge(maps, (; (k => marked(maps[k], v) for (k, v) in pairs(marks))...))
        camera = SCMOSCamera(32, 32, 0.1, m.readnoise; m.offset, m.gain, m.qe)
        step = DetectFitConfig(boxer = _boxer(300.0), fitter = GaussMLEConfig(psf_model = GaussianXYNB(0.13f0), backend = :cpu))
        smld = mktempdir(outdir -> analyze([counts], AnalysisConfig(; camera, steps = [step], outdir, verbose))[1].smld)
        near = [e for e in smld.emitters if hypot(e.x - x, e.y - y) < 0.1]
        @test length(near) == n
        return 1000 * (sum(e.x for e in near) / n - x)
    end
    for marks in ((; gain = 0.0), (; gain = NaN), (; qe = 0.0), (; qe = NaN), (; offset = NaN), (; readnoise = Inf), (; readnoise = NaN), (; readnoise = 0.0), (; gain = Inf, readnoise = Inf))
        @test abs(bias(marks)) < 2.5       # nm; the mean of 200 fits has an error of about 0.4
    end
    # It can hold any number, also in the movies of the frames.
    for reads in (0, 65535, NaN)
        @test abs(bias((; gain = 0.0); reads, verbose = Verbosity.DEBUG)) < 2.5
    end
end
