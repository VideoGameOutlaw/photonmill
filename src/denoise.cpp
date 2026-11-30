#include "render.h"

namespace pm {

Image denoise(const RenderResult& r, const Image& input, const std::vector<float>& variance, const V3& eye, int iterations, float strength, int threads) {
    const int W = input.w, H = input.h;
    Image cur = input;
    std::vector<float> var = variance;
    const float k[3] = {3.0f / 8, 1.0f / 4, 1.0f / 16};
    for (int it = 0; it < iterations; ++it) {
        const int step = 1 << it;
        Image out(W, H);
        std::vector<float> nv(var.size());
        // Blurring the variance steadies the luminance stop; the first pass needs a wide blur because
        // a pixel that missed every bright path also underestimates its own variance.
        const int vr = it == 0 ? 3 : 1;
        std::vector<float> sv(var.size());
        parallelFor(H, threads, [&](int y, int) {
            for (int x = 0; x < W; ++x) {
                float s = 0, w = 0;
                for (int dy = -vr; dy <= vr; ++dy)
                    for (int dx = -vr; dx <= vr; ++dx) {
                        int xx = x + dx, yy = y + dy;
                        if (xx < 0 || yy < 0 || xx >= W || yy >= H) continue;
                        float q = (vr + 1.0f - std::abs(dx)) * (vr + 1.0f - std::abs(dy));
                        if (length2(r.normal.px[size_t(yy) * W + xx] - r.normal.px[size_t(y) * W + x]) > 0.1f) continue;
                        s += q * var[size_t(yy) * W + xx];
                        w += q;
                    }
                sv[size_t(y) * W + x] = s / w;
            }
        });
        parallelFor(H, threads, [&](int y, int) {
            for (int x = 0; x < W; ++x) {
                const size_t i = size_t(y) * W + x;
                const V3 c = cur.px[i], n = r.normal.px[i], a = r.albedo.px[i];
                const V3 pos = r.position.px[i];
                // Pixels that average several surfaces have a short mean normal; they accept more neighbours.
                const float mixed = length2(n) > 1e-4f ? clampf(1 - length2(n), 0, 1) : 0.0f;  // zero: background
                const float planeTol = (0.006f * length(pos - eye) + 1e-4f) * (1 + 60 * mixed);
                const float normalTol = 0.06f + 0.5f * mixed, albedoTol = 0.004f + 0.05f * mixed;
                const float sl = strength * std::sqrt(std::max(0.0f, sv[i])) + 1e-6f + 1e-3f * c.y;
                V3 sum;
                float ws = 0, vs = 0;
                for (int dy = -2; dy <= 2; ++dy)
                    for (int dx = -2; dx <= 2; ++dx) {
                        int xx = x + dx * step, yy = y + dy * step;
                        if (xx < 0 || yy < 0 || xx >= W || yy >= H) continue;
                        const size_t j = size_t(yy) * W + xx;
                        float w = k[std::abs(dx)] * k[std::abs(dy)];
                        if (j != i) {
                            float ln = std::fabs(cur.px[j].y - c.y) / sl;
                            float dn = length2(r.normal.px[j] - n) / normalTol;
                            float da = length2(r.albedo.px[j] - a) / albedoTol;
                            float dd = std::fabs(dot(n, r.position.px[j] - pos)) / planeTol;
                            // Chromaticity must agree too, or spectral colours would bleed.
                            float cj = cur.px[j].x + cur.px[j].y + cur.px[j].z + 1e-6f, ci = c.x + c.y + c.z + 1e-6f;
                            float dc = (std::fabs(cur.px[j].x / cj - c.x / ci) + std::fabs(cur.px[j].z / cj - c.z / ci)) / (0.02f + 2.0f * strength * std::sqrt(std::max(0.0f, sv[i])) / (c.y + 1e-4f));
                            w *= std::exp(-ln - dn - da - dd - dc);
                        }
                        sum += cur.px[j] * w;
                        vs += var[j] * w * w;
                        ws += w;
                    }
                out.px[i] = sum / ws;
                nv[i] = vs / (ws * ws);
            }
        });
        cur.px.swap(out.px);
        var.swap(nv);
    }
    return cur;
}

}  // namespace pm
