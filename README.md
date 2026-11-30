# Photonmill

Photonmill is a spectral path tracer in C++20 that carries wavelengths instead of RGB, so prisms disperse, gold is yellow because of its measured indices, and soap films get their colours from interference.

![A beam of white light dispersed by a glass prism](gallery/prism.png)

> Built by Claude Opus 5.5, published as an experiment.

| | |
|---|---|
| ![Cut gems with caustics](gallery/gems.png) | ![Thin films in a box](gallery/cornell.png) |
| ![Metals and bokeh](gallery/still_life.png) | ![Light shafts in a corridor](gallery/corridor.png) |

All five images are renders of the files in `scenes/` at 1000 by 700 pixels. They stopped early on a time limit, at 72 to 96 camera samples per pixel and up to 90 million light paths, and both the camera and the caustic layer were cleaned with the built-in denoiser. Some denoiser blotching and leftover noise is visible, mostly in the corridor haze, the lens reflection and the dark caustics.

## Features

- Hero-wavelength sampling: four wavelengths per path over 360 to 830 nm.
- Sellmeier glasses (BK7, SF10, SF11, silica, sapphire, diamond, water), Cauchy glasses, blackbody and D65 emitters, complex indices for gold, copper, silver and aluminium.
- Materials: Lambert, rough conductor with multiple-scattering compensation, smooth and rough dielectric, interference film on a conductor or dielectric, soap bubble, coated diffuse.
- Shapes: triangles, spheres, parallelograms, analytic biconvex lenses, sphere-traced tori, lathed profiles, chamfered boxes and prisms, round brilliant and step-cut gems, OBJ meshes.
- Path tracing with next event estimation and multiple importance sampling, Russian roulette, homogeneous participating media, an importance-sampled analytic sky, collimated quad lights.
- Light tracing for caustics, combined with the path tracer by splitting path space.
- Thin-lens camera with a polygonal iris, Owen-scrambled Sobol points, adaptive sampling per tile, an a-trous denoiser.
- PNG and PFM writers, including the deflate encoder. No dependencies beyond the standard library.

## Build and run

```sh
cmake -S . -B build
cmake --build build -j 8
./build/photonmill scenes/prism.pm -o prism.png --width 500 --spp 64 --photons 10 --denoise 2
ctest --test-dir build --output-on-failure
```

`./build/photonmill --help` lists every option. Width, samples and photon counts in the scene files are for final quality; override them for a preview.

## How it works

**Spectra.** A path samples one hero wavelength in proportion to visual importance and takes three more at quarter rotations. Throughput is a vector of four values. When a path refracts through a dispersive interface the four directions differ, so the path continues with the hero alone and its weight is multiplied by four. Reflection keeps all four. Pixels accumulate CIE XYZ. Reflectance colours in scene files become smooth bounded spectra by fitting the three-parameter sigmoid of Jakob and Hanika with Gauss-Newton at load time.

**Caustics.** A path tracer cannot hit a 0.12 degree beam by chance, so `L S+ ... E` paths whose first vertex seen from the camera is not specular belong to a separate light tracer. It starts on an emitter, aims at the bounding ball of all specular objects, and connects every later non-specular vertex to the lens. The path tracer drops exactly that class, so the sum is unbiased without weighting the two. The tests compare this sum with pure path tracing, with and without fog and an open aperture.

**Collimated lights.** Next event estimation toward a narrow-cone quad samples a direction in the cone and walks back to the quad plane. Sampling the area would almost always fall outside the cone.

**Soap films.** The reflectance of a layer is the Airy sum with complex Fresnel amplitudes, evaluated at each carried wavelength for both polarisations. Crossing a bubble does not bend the ray, so shadow rays pass through it and collect its spectral transmittance instead of being blocked.

**Metals.** The GGX lobe is sampled by visible normals. Single scattering loses energy on rough surfaces; the missing part returns through the Kulla-Conty term using a table built at startup. The white furnace test holds this to within 2 percent.

**Sampling.** Each pair of dimensions is a two-dimensional Sobol net with its own Owen scramble and shuffled index. The second Sobol coordinate multiplies the index by the Pascal matrix modulo 2, done with five shift-and-xor steps.

**Intersection.** A 16-bin SAH binary tree is collapsed to a four-wide tree whose boxes are stored as arrays, so the compiler can vectorise the slab test for baseline SSE2 or NEON. Nothing needs AVX2, and `-ffast-math` is not used.

**Denoising.** Four a-trous passes stop at edges in normal, albedo, distance to the tangent plane, luminance scaled by the estimated variance, and chromaticity. In haze the guides come from the surface behind it.

## Scene files

One statement per line, `#` starts a comment, a leading `+` continues the previous line.

```
film width 800 height 600 spp 128 depth 12 exposure 1 photons 20
camera eye 0 2 6 look 0 1 0 fov 40 aperture 0.1 focus 6 blades 6
material floor diffuse color 0.6 0.6 0.6
material glass dielectric sf11            # or 1.5, or: cauchy 1.45 0.0035
material gold metal gold rough 0.2        # or numeric n k; add: film 120 2.4
material soap bubble thickness 400
medium haze scatter 0.05 0.05 0.05 absorb 0.001 0.001 0.001 g 0.5
fog haze                                  # or attach with: dielectric bk7 medium NAME
quad at -5 0 -5 u 0 0 10 v 10 0 0 material floor
sphere at 0 1 0 radius 1 material glass
quad at -1 5 -1 u 2 0 0 v 0 0 2 emit blackbody 5000 power 5
env zenith 0.1 0.2 0.4 horizon 0.4 0.4 0.4 ground 0.1 0.1 0.1
```

A quad emits along `u` cross `v`; `cone DEG` collimates it. Other shapes are `lens`, `torus`, `box`, `prism`, `brilliant`, `stepcut`, `lathe ... profile r y r y ...` (repeat a point for a crease) and `obj FILE`. Mistakes are reported with file, line, column and a suggestion:

```
scene.pm:2:26: unknown material 'gols' (did you mean 'gold'?)
```

## Tests

The suites check known results: CIE white points and Planckian chromaticities, catalogue indices and Abbe numbers, Fresnel against the sine and tangent laws, quarter-wave and half-wave films, white furnace and reciprocity for the BSDFs, sampled against uniformly integrated albedo, BVH against brute force, prism minimum deviation, the lensmaker distance, sphere-light irradiance, Beer-Lambert, light sampling densities, equality of three estimators, Sobol net properties, PNG, zlib and PFM round trips, and parser messages.

## Limitations

- Colour matching functions are the Wyman, Sloan and Shirley analytic fit, not the tabulated standard. Metal indices are coarse samples of published tables, transcribed by hand.
- Rough dielectrics and the coat of coated materials use single scattering and lose energy when rough. At the extremes the tests cover, a lossless rough dielectric seen from inside returns about 65 percent and a rough coat over white about 67 percent at grazing angles.
- Nested dielectrics are not tracked: every refractive surface borders air or the scene fog.
- Light tracing covers quad and sphere lights, not the sky. Caustics seen inside a mirror or through glass are left to the path tracer and converge slowly; the scenes use `clamp`, which is biased, to contain them. The denoiser is biased too.
- Lights are picked half uniformly and half by power, without regard to position. Media are homogeneous. Emissive triangles are not supported. Polarisation is averaged.
- Spectral colours outside sRGB are desaturated at constant luminance, so a rendered rainbow is less vivid than the real one.

## License

MIT
