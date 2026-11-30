#pragma once
#include <functional>
#include "image.h"
#include "integrator.h"

namespace pm {

struct RenderOptions {
    int threads = 8;
    int spp = 64;            // maximum per pixel
    int passSpp = 8;
    float threshold = 0.0f;  // relative tile error that stops adaptive sampling; 0 disables
    double photons = 0;      // light paths
    uint32_t seed = 1;
    double timeLimit = 0;    // seconds for the camera pass, 0 is unlimited
    PathOptions path;
    std::function<void(const std::string&)> progress;
};

struct RenderResult {
    Image camera;                // XYZ radiance from the path tracer
    Image light;                 // XYZ radiance from the light tracer
    std::vector<float> lightVariance;
    std::vector<float> variance; // variance of the pixel mean of Y
    Image normal, albedo, position;  // first-hit guides for the denoiser
    std::vector<int> samples;
    double cameraSeconds = 0, lightSeconds = 0;
    uint64_t cameraPaths = 0, lightPaths = 0;
};

RenderResult render(const Scene& sc, const RenderOptions& opt);
// Runs fn(i) for i in [0, n) on a small pool.
void parallelFor(int n, int threads, const std::function<void(int item, int thread)>& fn);

// Edge-avoiding a-trous wavelet filter guided by normal, albedo, plane distance and variance.
Image denoise(const RenderResult& r, const Image& input, const std::vector<float>& variance, const V3& eye, int iterations, float strength, int threads);

}  // namespace pm
