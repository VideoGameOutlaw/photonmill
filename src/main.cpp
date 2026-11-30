#include <cstdio>
#include <cstdlib>
#include <iostream>
#include "png.h"
#include "render.h"

using namespace pm;

static const char* kUsage =
    "usage: photonmill scene.pm [options]\n"
    "  -o FILE            output PNG (default out.png)\n"
    "  --pfm FILE         also write linear RGB as a PFM\n"
    "  --spp N            maximum camera samples per pixel\n"
    "  --photons M        light paths in millions (0 disables light tracing)\n"
    "  --width N --height N\n"
    "  --exposure X       override the film exposure\n"
    "  --threshold E      adaptive sampling: stop a tile at relative error E (default 0.01, 0 = off)\n"
    "  --time S           stop the camera pass after about S seconds\n"
    "  --threads N        worker threads (default 8)\n"
    "  --depth N --seed N --clamp X\n"
    "  --denoise K        a-trous strength, 0 = off (default 0)\n"
    "  --quiet\n";

int main(int argc, char** argv) {
    std::string in, out = "out.png", pfm;
    int spp = -1, width = -1, height = -1, threads = 8, depth = -1;
    double photons = -1, time = 0;
    float threshold = 0.01f, denoiseK = 0, clamp = -1, exposure = -1;
    uint32_t seed = 1;
    bool quiet = false;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto val = [&]() -> double {
            char* e = nullptr;
            const char* s = i + 1 < argc ? argv[++i] : "";
            double v = std::strtod(s, &e);
            if (e == s || *e) { std::fprintf(stderr, "photonmill: %s needs a number\n", a.c_str()); std::exit(2); }
            return v;
        };
        auto str = [&]() -> std::string {
            if (i + 1 >= argc) { std::fprintf(stderr, "photonmill: %s needs a file name\n", a.c_str()); std::exit(2); }
            return argv[++i];
        };
        if (a == "-o") out = str();
        else if (a == "--pfm") pfm = str();
        else if (a == "--spp") spp = int(val());
        else if (a == "--photons") photons = val();
        else if (a == "--width") width = int(val());
        else if (a == "--height") height = int(val());
        else if (a == "--exposure") exposure = float(val());
        else if (a == "--threshold") threshold = float(val());
        else if (a == "--time") time = val();
        else if (a == "--threads") threads = int(val());
        else if (a == "--depth") depth = int(val());
        else if (a == "--seed") seed = uint32_t(val());
        else if (a == "--clamp") clamp = float(val());
        else if (a == "--denoise") denoiseK = float(val());
        else if (a == "--quiet") quiet = true;
        else if (a == "-h" || a == "--help") { std::cout << kUsage; return 0; }
        else if (a[0] == '-' || !in.empty()) { std::fprintf(stderr, "photonmill: unexpected argument '%s'\n%s", a.c_str(), kUsage); return 2; }
        else in = a;
    }
    if (in.empty()) { std::cerr << kUsage; return 2; }
    try {
        Scene sc = loadScene(in);
        auto& f = sc.film;
        if (width > 0) {
            if (height <= 0) f.height = std::max(1, f.height * width / f.width);
            f.width = width;
        }
        if (height > 0) f.height = height;
        sc.camera.width = f.width;
        sc.camera.height = f.height;
        sc.camera.finalize();
        if (exposure > 0) f.exposure = exposure;
        RenderOptions o;
        o.threads = std::max(1, threads);
        o.spp = std::max(1, spp > 0 ? spp : f.spp);
        o.threshold = threshold;
        o.photons = (photons >= 0 ? photons : f.photons) * 1e6;
        o.seed = seed;
        o.timeLimit = time;
        o.path.maxDepth = depth > 0 ? depth : f.depth;
        o.path.clamp = clamp >= 0 ? clamp : f.clamp;
        if (!quiet) o.progress = [](const std::string& s) { std::fprintf(stderr, "\r%-70s", s.c_str()); };
        RenderResult r = render(sc, o);
        if (!quiet) std::fprintf(stderr, "\n");
        std::printf("%s: %d primitives, %d BVH nodes, %.1f M camera paths in %.1f s, %.1f M light paths in %.1f s, %.1f spp mean\n", in.c_str(),
                    int(sc.geometry.prims.size()), int(sc.geometry.bvh().nodes().size()), r.cameraPaths * 1e-6, r.cameraSeconds, r.lightPaths * 1e-6,
                    r.lightSeconds, double(r.cameraPaths) / (double(f.width) * f.height));
        Image xyz = r.camera, caustics = r.light;
        if (denoiseK > 0) {
            xyz = denoise(r, r.camera, r.variance, sc.camera.eye, 5, denoiseK, o.threads);
            if (r.lightPaths) caustics = denoise(r, r.light, r.lightVariance, sc.camera.eye, 3, denoiseK * 0.6f, o.threads);
        }
        for (size_t i = 0; i < xyz.px.size(); ++i) xyz.px[i] += caustics.px[i];
        Image rgb = xyzToRgbImage(xyz, f.exposure);
        if (!pfm.empty()) writePfm(pfm, rgb);
        bloom(rgb, f.bloom);
        writeFile(out, encodePng(f.width, f.height, toneMap(rgb)));
    } catch (const std::exception& e) {
        std::fprintf(stderr, "photonmill: %s\n", e.what());
        return 1;
    }
    return 0;
}
