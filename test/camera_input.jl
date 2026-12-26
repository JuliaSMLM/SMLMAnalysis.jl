using SMLMAnalysis
using Logging
using Random
using Statistics
using Test

# Images that do not hold what the camera says: raw counts of an sCMOS camera given with an
# IdealCamera, and TIFF pixels that are not counts. All gave wrong photon numbers or a message about
# something else.
const SA = SMLMAnalysis
const NX, NY, FRAMES = 64, 48, 200
const RAW = SCMOSCamera(NX, NY, 0.1, 1.6; offset = 100.0, gain = 0.46, qe = 0.72)
const IDEAL = IdealCamera(NX, NY, 0.1)

# One molecule of 1200 photons in every frame over 10 photons per pixel; more with `per_frame`
function _images(camera; per_frame = 1, bg = 10.0, kwargs...)
    Random.seed!(1)
    molecules = [
        SA.Emitter2DFit{Float64}(0.8 + 4.8 * rand(), 0.8 + 3.2 * rand(), 1200.0, 0.0, 0.0, 0.0, 0.0, 0.0; frame)
            for frame in 1:FRAMES for _ in 1:per_frame
    ]
    smld = SA.BasicSMLD(molecules, camera, FRAMES, 1)
    return SA.gen_images(smld, SA.MicroscopePSFs.GaussianPSF(0.13); bg, support = 0.8, kwargs...)[1]
end

function _detect(images, camera; box = 9)
    log = Test.TestLogger(min_level = Logging.Warn)
    cfg = DetectFitConfig(; camera, boxer = BoxerConfig(boxsize = box, psf_sigma = 0.13, backend = :cpu), fitter = GaussMLEConfig(psf_model = GaussianXYNBS(), backend = :cpu))
    smld, _ = with_logger(() -> analyze(images, cfg; verbose = 0), log)
    return smld, [r.message for r in log.logs]
end

@testset "raw camera counts with an IdealCamera give a warning" begin
    counts = _images(RAW; camera_noise = true)
    right, warnings = _detect(counts, RAW)
    @test isempty(warnings)
    @test median(e.photons for e in right.emitters) ≈ 1200 * 0.72 rtol = 0.03     # photoelectrons

    # As numbers: the noise gives it away. The photons are too many by the gain.
    wrong, warnings = _detect(counts, IDEAL)
    @test median(e.photons for e in wrong.emitters) > 1500
    @test occursin(r"less noisy than the camera model says .* give an SCMOSCamera", only(warnings))
    # As the integers a camera writes, whatever their noise
    _, warnings = _detect(round.(UInt16, max.(counts, 0)), IDEAL)
    @test occursin(r"unsigned integers, as cameras write them, but an IdealCamera .* give an SCMOSCamera", only(warnings))
    # An sCMOS camera without its offset and gain takes them for photons too, and so does either with
    # the numbers a microscope's file is read into, over a background so bright that the noise looks right.
    bare = SCMOSCamera(NX, NY, 0.1, 1.6)
    @test occursin(r"a camera with offset 0 and gain 1 takes pixel values as photons", only(_detect(round.(UInt16, max.(counts, 0)), bare)[2]))
    @test occursin("come from a camera file", SA._counts_problem(IDEAL, zeros(Float32, 2, 2, 2), true))
    @test isempty(SA._counts_problem(RAW, zeros(UInt16, 2, 2, 2), true)) && isempty(SA._counts_problem(IDEAL, zeros(Float32, 2, 2, 2), false))
    @test isempty(_detect(round.(UInt16, max.(counts, 0)), RAW)[2])
    # A camera of the right kind with a wrong offset
    shifted = SCMOSCamera(NX, NY, 0.1, 1.6; offset = 40.0, gain = 0.46, qe = 0.72)
    @test occursin(r"less noisy .* Check the camera's offset", only(_detect(counts, shifted)[2]))
end

@testset "images of photons give none" begin
    @test isempty(_detect(_images(IDEAL; poisson_noise = true), IDEAL)[2])
    @test isempty(_detect(_images(IDEAL; poisson_noise = true, per_frame = 8), IDEAL)[2])
    # No background: the fitter takes at least 0.01 photons per pixel, so nearly all p-values are 1, and rightly.
    dark, warnings = _detect(_images(IDEAL; poisson_noise = true, bg = 0.0), IDEAL; box = 13)
    @test median(e.pvalue for e in dark.emitters) > 0.95 && isempty(warnings)
end

@testset "a TIFF as TiffImages opens it" begin
    Colors = SA.CairoMakie.Makie.Colors
    N0f16 = Colors.FixedPointNumbers.N0f16
    counts = round.(UInt16, max.(_images(RAW; camera_noise = true), 0))
    opened = reinterpret(Colors.Gray{N0f16}, counts)          # gray values from 0 to 1
    cfg = DetectFitConfig(camera = RAW, boxer = BoxerConfig(boxsize = 9, psf_sigma = 0.13, backend = :cpu))
    advice = r"reinterpret\(UInt16, stack\)"
    @test_throws advice analyze(opened, cfg)
    @test_throws advice analyze([opened], cfg)
    @test_throws advice analyze(opened, AnalysisConfig(camera = RAW, steps = [cfg]))
    # Turned into numbers, but not into counts: nothing is found, and the message says why.
    @test_throws advice with_logger(() -> analyze(Float32.(opened), cfg; verbose = 0), NullLogger())
    # Counts of 8 bits, and numbers of 32
    @test_throws r"reinterpret\(UInt8, stack\)" analyze(reinterpret(Colors.Gray{Colors.FixedPointNumbers.N0f8}, zeros(UInt8, 32, 32, 2)), cfg)
    @test_throws r"reinterpret\(Float32, stack\)" analyze(Colors.Gray{Float32}.(zeros(Float32, 32, 32, 2)), cfg)
    @test_throws r"reinterpret\(Int16, stack\)" analyze(reinterpret(Colors.Gray{Colors.FixedPointNumbers.Q0f15}, zeros(Int16, 32, 32, 2)), cfg)
    @test_throws r"reinterpret\(UInt32, stack\)" analyze(reinterpret(Colors.Gray{Colors.FixedPointNumbers.N0f32}, zeros(UInt32, 32, 32, 2)), cfg)
    # No advice for color, whatever its size, nor for a type that says nothing.
    for T in (Colors.RGBA{Colors.FixedPointNumbers.N0f8}, Colors.RGB{Colors.FixedPointNumbers.N0f8}, Any, Number)
        said = try
            analyze(Array{T}(undef, 8, 8, 2), cfg)
        catch e
            sprint(showerror, e)
        end
        @test occursin("its pixels are not of a known number type", said) && !occursin("reinterpret", said)
    end
    # The advice works.
    @test Array(reinterpret(UInt16, opened)) == counts
end
