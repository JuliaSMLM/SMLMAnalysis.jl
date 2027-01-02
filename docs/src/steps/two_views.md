```@meta
CurrentModule = SMLMAnalysis
```

# Learned PSF & Two Views

Detection and fitting can use a PSF that was learned from the sample or from beads instead of a Gaussian. The fit then gives
x, y and z. The same step fits movies that hold two images of each molecule: the two polarizations behind a beam splitter, or
two focal planes. Both are settings of `DetectFitConfig` (see [Detection & Fitting](@ref)); the steps that follow stay as they are.

## One view

```julia
steps = [
    DetectFitConfig(boxer = BoxerConfig(boxsize = 13, psf_sigma = 0.15, min_photons = 300),
                    psf_file = "calibration/psf.h5", psf_z_range = (-0.6, 0.6)),
    FilterConfig(photons = (500, Inf), precision = (0.0, 0.03), z = (-0.55, 0.55), sigma_z = (0.0, 0.05)),
    FrameConnectConfig(max_frame_gap = 5),
    DriftConfig(degree = 2),
    RenderConfig(zoom = 20, colormap = :inferno),
]
(result, info) = analyze(image_stacks, AnalysisConfig(; camera = cam, steps, outdir = "output/"))
```

- `psf_file` holds the PSF: a 3D `SplinePSF`, as `save_psf` of [PSFLearning](https://github.com/JuliaSMLM/PSFLearning.jl) or of
  MicroscopePSFs writes it. It takes the place of `fitter.psf_model`, which stays at its default. To set something else of the
  fitter, such as `GaussMLEConfig(backend = :cpu)`, leave out `psf_model` there too.
- `psf_z_range` is the range of z to fit in, in microns. Without it the fit searches all that the table covers, and more
  molecules end far off. Take the range in which PSFLearning found its molecules. Fits that end at a limit of it
  are dropped, so make it wider than the sample.
- **Box size.** The box must hold the spot at the ends of the z range, where it is widest, and the table must reach half the diagonal of the box plus one pixel. The step stops with an
  error when it does not.
- **Detection** looks for spots of width `psf_sigma`. Take the width of the spot in the middle of the z range. Out of focus the same number of photons
  stands out less, so set `min_photons` lower than for a flat sample; the [threshold](@ref "Detection threshold") of the report is that of a spot in focus.

Keep molecules near the ends of the z range out of the result with `FilterConfig(z = ...)`: there the fit has only one side to go to.

## Two views on one camera

The PSF file holds the PSFs of both views, and with them how the views lie to each other (the registration), how the light divides between them, and
how far their focal planes are apart. The fit takes these as they are. The movie's settings say where on the camera the views are:

```julia
DetectFitConfig(boxer = BoxerConfig(boxsize = 13, psf_sigma = 0.15, min_photons = 150),
                psf_file = "calibration/psf_hv.h5", psf_z_range = (-0.6, 0.6),
                views = TwoViewConfig(region1 = (x = 1:256, y = 1:512),       # columns and rows of view 1
                                      region2 = (x = 257:512, y = 1:512)))
```

View 1 is the PSF's reference channel. Positions come out in its coordinates, and the camera of the result is its part of the camera.

Molecules are detected in each view. One of view 2 that lies within `pair_distance` of one of view 1, after the registration, is the same molecule. A box is cut in both views for
every molecule found in either, and both boxes are fitted at once, with one position, one photon number for both images, and a background for each.

- **`min_photons` counts the photons of one view.** With an even split that is half the photons of the molecule; a molecule is kept when one view reaches the threshold.
- **`photons`** of the result is the sum of both views. `bg` is the background of view 1 and `bg2` that of view 2.
- **The edges.** A molecule whose place in the other view lies outside that view is left out. The report counts them.

Both images together locate a molecule better than one of them. In simulated movies with 3000 photons for each molecule in both images together, 10 photons of background per pixel in each, and pixels
of 0.1 µm (errors in nm, rms):

| | x | y | z |
|---|---|---|---|
| two polarizations, astigmatic PSF: view 1 by itself | 5.9 | 6.1 | 13.4 |
| both views | 3.9 | 4.2 | 9.7 |
| two planes 0.5 µm apart, no astigmatism: both views | 3.8 | 4.0 | 13.2 |

These are the best possible errors, to within 5 %, and the stated uncertainties were right to within 3 %. With two planes and no astigmatism, one view by itself does not tell on which side of its focus a
molecule is.

### Where the registration counts from

The registration is a map between positions in microns, so it holds only for the coordinates it was made in. `origin` says which these are:

- `origin = :chip`, the default: both views are counted from the corner of the camera. Use it when the PSF was learned with boxes that kept their place on the camera.
- `origin = :view`: each view is counted from its own first pixel. Use it when the halves were cut out first, and the PSF was learned on them.

A mirrored view has to be turned round before its PSF can be learned. A range that runs backward does the same here, and needs `origin = :view`:

```julia
TwoViewConfig(region1 = (x = 1:256, y = 512:-1:257),      # the upper half, turned round
              region2 = (x = 1:256, y = 1:256), origin = :view)
```

## A camera for each view

Give the images as a pair, view 1 first, and the second camera in `TwoViewConfig`:

```julia
steps = [DetectFitConfig(boxer = ..., psf_file = "calibration/psf.h5", views = TwoViewConfig(camera2 = cam2)), ...]
analyze((stacks1, stacks2), AnalysisConfig(; camera = cam1, steps))
```

From files, `path` or `paths` are those of view 1 and `paths2` in `TwoViewConfig` those of view 2, one for one. Frame by frame the two must show the same moment. Each camera can have a region too.

## Is the registration right?

The fit cannot tell. A registration that is off by 30 nm moves the positions by about 15 nm, and the uncertainties do not show it. So detection compares the views in every run: up to 1000
molecules of each dataset that were found in both views are also fitted in each view by itself, and the two places must agree. The report `stats.md` gives

- how far view 2 lies from where the registration puts it, with the standard error, and over the whole field, where a turn or a wrong scale shows;
- how much single molecules scatter about that, compared with their stated uncertainties: 1 when these are right;
- the share of the light in view 1, beside that of the PSF.

The figure `registration.png` shows the same, and `detection_overlay_view2.png` the boxes in view 2. The numbers are in [`DetectFitInfo`](@ref SMLMAnalysis.DetectFitInfo)`.two_views`.

A warning comes when the views are 10 nm or more apart (rms over the field) and this is at least 4 times its error, when most pairs are not the same molecule, when view 2 moved between datasets, or when
the molecules of view 2 lie farther off than the pair distance; then it says where they are, up to 3 µm. In simulated movies of 216 molecules it noticed every error of 15 nm or more: shifts, turns,
a wrong scale and a mirrored view. In 20 movies with the right registration it stayed silent, and the measured shift was 0.4 nm or less in most.

What to check after a warning: that view 1 is the reference channel of the PSF, that the regions and `origin` are those of the learning, and that nothing in the light path was touched since. If it was, learn the PSF again.

## Molecules bright in one view only

They are found and kept, because detection looks in both views. But the split of the light is fixed in the PSF, and a molecule that divides its light otherwise does not fit the model. In simulated movies with
two polarizations, an even split in the PSF and the same number of photons in all:

| Share of the light in view 1 | 0.5 | 0.6 | 0.7 | 0.8 | 1.0 |
|---|---|---|---|---|---|
| found | 100 % | 100 % | 100 % | 100 % | 100 % |
| error in x, nm | 4.6 | 4.3 | 4.2 | 4.2 | 4.6 |
| error in z, nm | 9.9 | 10 | 10 | 11 | 21 |
| error in z over the stated one | 1.0 | 1.0 | 1.0 | 1.0 | 1.8 |
| photons, over the true number | 1.00 | 1.00 | 0.99 | 0.97 | 0.91 |
| p-value above 0.01 | 99 % | 46 % | 0 % | 0 % | 0 % |

So **do not filter a polarization movie by p-value** when the molecules are not free to turn: that removes them by their direction. Their x and y are right, and their z is less certain than stated when nearly all light is in one
view. This holds where the two views have PSFs of the same shape.

With two focal planes the light divides evenly for every molecule, and the p-value can be used. There a wrong split in the PSF file shifts z: a share of 0.6 taken for 0.5 moved it by 40 nm.

## The steps that follow

- **Filter**: `z` and `sigma_z` work as for any 3D fit. Cuts on the width, `psf_sigma`, have no effect, because these fits have none.
- **Frame connection** links in x, y and z, and its tracks are 3D localizations without `bg2` and p-value. In simulated movies the uncertainties of the tracks were right to within 7 %.
- **Drift correction** corrects z too.
- **Rendering** draws x and y, and can color by z.
- **Bayesian grouping** uses x and y. It leaves z out and says so, so molecules above each other are grouped as one.
- **Saved files** keep everything, `bg2` included.

## Settings

```@docs
TwoViewConfig
SMLMAnalysis.TwoViewInfo
```
