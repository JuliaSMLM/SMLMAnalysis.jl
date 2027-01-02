# Simulated movies of molecules in two views of one camera, for two_views.jl and long/two_views.jl. Only functions, no tests.
using SMLMAnalysis
using SMLMAnalysis: SMLMCore, SMLMSim
using MicroscopePSFs: MicroscopePSFs
using Random
using Statistics

const PX = 0.1       # pixel size, microns

molecule(x, y, z, photons, frame) = SMLMAnalysis.Emitter3DFit{Float64}(x, y, z, photons, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0; frame)
as_smld(molecules, camera, n_frames) = SMLMAnalysis.BasicSMLD(molecules, camera, n_frames, 1, Dict{String, Any}())

# A PSF as a table: astigmatic, or without aberrations.
function psf_table(; astigmatism = 0.5, lateral = 1.0, axial = 0.6)
    zc = MicroscopePSFs.ZernikeCoefficients(15)
    zc.phase[6] = astigmatism
    return MicroscopePSFs.SplinePSF(
        MicroscopePSFs.ScalarPSF(1.2, 0.6, 1.33; zernike_coeffs = zc);
        lateral_range = lateral, axial_range = axial, lateral_step = 0.05, axial_step = 0.05
    )
end

# A camera with two views of n x n pixels side by side, and 8 dark columns between them.
two_regions(n) = (x = 1:n, y = 1:n), (x = (n + 9):(2n + 8), y = 1:n)
two_view_camera(n) = IdealCamera(2n + 8, n, PX)

# Where view 2 lies on the camera: turned by `turn` degrees and scaled about the middle of view 1, which goes to the middle of view 2 plus `shift`.
function registration(n; turn = 1.0, scale = 1.01, shift = (0.12, -0.07), mirror = false)
    a = scale .* [cosd(turn) -sind(turn); sind(turn) cosd(turn)]
    mirror && (a = a * [1 0; 0 -1])
    middle = [n * PX / 2, n * PX / 2]
    return hcat(a, middle .+ [(n + 8) * PX, 0] .+ collect(shift) .- a * middle)
end
two_psfs(psf, n; share = 0.5, z_offset = 0.0, kw...) = MicroscopePSFs.MultiChannelPSF(;
    channels = [psf, psf], registration = [[1.0 0 0; 0 1 0], registration(n; kw...)], transmission = [share, 1 - share], z_offset = [0.0, z_offset]
)

# Molecules at random places, `per_frame` in each frame, at least 1.4 um apart and 0.7 um from the edge of view 1.
function isolated_molecules(rng, n, n_frames; per_frame = 3, photons = 3000.0, z = 0.3)
    molecules = typeof(molecule(0.0, 0.0, 0.0, 0.0, 1))[]
    for f in 1:n_frames
        places = NTuple{2, Float64}[]
        for _ in 1:1000
            length(places) == per_frame && break
            p = (0.7 + (n * PX - 1.4) * rand(rng), 0.7 + (n * PX - 1.4) * rand(rng))
            all(q -> hypot((p .- q)...) > 1.4, places) && push!(places, p)
        end
        append!(molecules, [molecule(p..., z * (2 * rand(rng) - 1), photons, f) for p in places])
    end
    return molecules
end

# The camera's images: each view draws its share of the light where the registration puts the molecule. `shares[k]` is the share of view 1.
function two_view_images(psfs, n, molecules, n_frames; bg = 5.0, seed = 1, shares = nothing)
    camera = two_view_camera(n)
    images = fill(bg, n, 2n + 8, n_frames)
    for v in 1:2
        share(k) = shares === nothing ? psfs.transmission[v] : v == 1 ? shares[k] : 1 - shares[k]
        own = [molecule(MicroscopePSFs.channel_position(psfs, v, e.x, e.y, e.z)..., e.photons * share(k), e.frame) for (k, e) in enumerate(molecules)]
        images .+= first(SMLMSim.gen_images(as_smld(filter(e -> e.photons > 0, own), camera, n_frames), psfs.channels[v]; support = 1.0))
    end
    Random.seed!(seed)
    SMLMSim.poisson_noise!(images)
    return Float32.(images)
end

# For each molecule the index of the nearest localization in its frame within 0.25 um in x and y, or 0.
function nearest(molecules, fits)
    return map(molecules) do t
        near = [(hypot(e.x - t.x, e.y - t.y), k) for (k, e) in enumerate(fits) if e.frame == t.frame]
        isempty(near) ? 0 : minimum(near)[1] <= 0.25 ? minimum(near)[2] : 0
    end
end
