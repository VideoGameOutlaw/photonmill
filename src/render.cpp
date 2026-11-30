#include "render.h"
#include <atomic>
#include <chrono>
#include <thread>

namespace pm {

void parallelFor(int n, int threads, const std::function<void(int, int)>& fn) {
    threads = std::max(1, std::min(threads, n));
    std::atomic<int> next{0};
    auto work = [&](int t) {
        for (int i; (i = next.fetch_add(1)) < n;) fn(i, t);
    };
    std::vector<std::thread> pool;
    for (int t = 1; t < threads; ++t) pool.emplace_back(work, t);
    work(0);
    for (auto& t : pool) t.join();
}

namespace {
constexpr int kTile = 16;
double now() {
    using namespace std::chrono;
    return duration<double>(steady_clock::now().time_since_epoch()).count();
}
struct LightFilm {
    Image im;
    std::vector<float> y2;
};
}  // namespace

RenderResult render(const Scene& sc, const RenderOptions& opt) {
    const int W = sc.film.width, H = sc.film.height;
    RenderResult r;
    r.camera = Image(W, H);
    r.normal = Image(W, H);
    r.albedo = Image(W, H);
    r.position = Image(W, H);
    r.variance.assign(size_t(W) * H, 0);
    r.samples.assign(size_t(W) * H, 0);
    std::vector<float> sumY2(size_t(W) * H, 0);
    std::vector<V3> albedo;
    for (const auto& m : sc.materials) {
        V3 c = spdToXyz(m.albedo);
        albedo.push_back(m.type == MatType::Diffuse || m.type == MatType::Coated ? c : V3(0.5f, 0.5f, 0.5f));
    }
    PathOptions path = opt.path;
    path.lightTracing = opt.photons > 0 && sc.casterRadius > 0 && !sc.lights.empty();

    const int tx = (W + kTile - 1) / kTile, ty = (H + kTile - 1) / kTile;
    struct Tile { int n = 0; bool done = false; };
    std::vector<Tile> tiles(size_t(tx) * ty);
    const double t0 = now();
    std::atomic<uint64_t> paths{0};
    for (;;) {
        std::vector<int> active;
        for (int i = 0; i < int(tiles.size()); ++i) if (!tiles[i].done) active.push_back(i);
        if (active.empty()) break;
        parallelFor(int(active.size()), opt.threads, [&](int a, int) {
            Tile& tile = tiles[active[a]];
            const int x0 = (active[a] % tx) * kTile, y0 = (active[a] / tx) * kTile;
            const int x1 = std::min(W, x0 + kTile), y1 = std::min(H, y0 + kTile);
            const int count = std::min(opt.passSpp, opt.spp - tile.n);
            double err = 0;
            for (int y = y0; y < y1; ++y)
                for (int x = x0; x < x1; ++x) {
                    const size_t i = size_t(y) * W + x;
                    const uint32_t pixelSeed = hashCombine(hashCombine(opt.seed, uint32_t(x)), uint32_t(y));
                    for (int k = 0; k < count; ++k) {
                        Sampler s(pixelSeed, uint32_t(tile.n + k));
                        Waves w = Waves::sample(s.get1D());
                        P2 j = s.get2D(), lens = s.get2D();
                        Ray ray = sc.camera.generate(x + j.x, y + j.y, lens);
                        Features f;
                        const bool wantF = tile.n + k < 32;
                        Spec L = tracePath(sc, ray, w, s, path, wantF ? &f : nullptr);
                        V3 c = specToXyz(L, w);
                        if (!(std::isfinite(c.x) && std::isfinite(c.y) && std::isfinite(c.z))) c = V3();
                        r.camera.px[i] += c;
                        sumY2[i] += c.y * c.y;
                        if (wantF && f.set) {
                            r.normal.px[i] += f.normal;
                            if (f.material >= 0) r.albedo.px[i] += albedo[f.material];
                            r.position.px[i] += f.position;
                        }
                    }
                    const int n = tile.n + count;
                    const float mean = r.camera.px[i].y / n;
                    const float var = n > 1 ? std::max(0.0f, sumY2[i] / n - mean * mean) / (n - 1) : 0;
                    r.variance[i] = var;
                    err += std::sqrt(var) / (mean + 0.05f / sc.film.exposure);
                }
            tile.n += count;
            paths += uint64_t(count) * uint64_t((x1 - x0) * (y1 - y0));
            err /= double((x1 - x0) * (y1 - y0));
            if (tile.n >= opt.spp || (opt.threshold > 0 && tile.n >= 16 && err < opt.threshold)) tile.done = true;
        });
        if (opt.progress) {
            size_t left = 0;
            int mx = 0;
            for (auto& t : tiles) { left += !t.done; mx = std::max(mx, t.n); }
            opt.progress("camera: " + std::to_string(mx) + " spp, " + std::to_string(left) + " tiles active, " + std::to_string(int(now() - t0)) + " s");
        }
        if (opt.timeLimit > 0 && now() - t0 > opt.timeLimit) break;
    }
    r.cameraPaths = paths;
    r.cameraSeconds = now() - t0;
    for (int y = 0; y < H; ++y)
        for (int x = 0; x < W; ++x) {
            const size_t i = size_t(y) * W + x;
            const int n = tiles[size_t(y / kTile) * tx + x / kTile].n, nf = std::min(n, 32);
            r.samples[i] = n;
            r.camera.px[i] *= 1.0f / n;
            r.normal.px[i] *= 1.0f / nf;
            r.albedo.px[i] *= 1.0f / nf;
            r.position.px[i] *= 1.0f / nf;
        }

    r.light = Image(W, H);
    r.lightVariance.assign(size_t(W) * H, 0);
    if (path.lightTracing) {
        const double t1 = now();
        const int chunk = 1 << 14;
        const int chunks = std::max(1, int(opt.photons / chunk));
        const double total = double(chunks) * chunk, norm = 1 / total;
        std::vector<LightFilm> films(std::max(1, opt.threads));
        std::atomic<int> done{0};
        parallelFor(chunks, opt.threads, [&](int c, int t) {
            if (films[t].y2.empty()) films[t] = {Image(W, H), std::vector<float>(size_t(W) * H, 0.0f)};
            for (int k = 0; k < chunk; ++k) {
                Sampler s(hashCombine(opt.seed, 0x9e3779b9u), uint32_t(c) * uint32_t(chunk) + uint32_t(k));
                Waves w = Waves::sample(s.get1D());
                traceLightPath(sc, w, s, path.maxDepth, norm, [](void* ctx, float px, float py, const V3& v) {
                    LightFilm& f = *static_cast<LightFilm*>(ctx);
                    const int x = std::min(f.im.w - 1, int(px)), y = std::min(f.im.h - 1, int(py));
                    f.im.at(x, y) += v;
                    f.y2[size_t(y) * f.im.w + x] += v.y * v.y;
                }, &films[t]);
            }
            int d = ++done;
            if (opt.progress && t == 0 && (d & 63) == 0) opt.progress("light: " + std::to_string(int(100.0 * d / chunks)) + "%, " + std::to_string(int(now() - t1)) + " s");
        });
        // Splats are rare independent events, so the sum of squares estimates the variance.
        for (const auto& f : films)
            for (size_t i = 0; i < f.y2.size(); ++i) {
                r.light.px[i] += f.im.px[i];
                r.lightVariance[i] += f.y2[i];
            }
        r.lightPaths = uint64_t(total);
        r.lightSeconds = now() - t1;
    }
    return r;
}

}  // namespace pm
