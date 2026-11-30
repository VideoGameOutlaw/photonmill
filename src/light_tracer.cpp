#include "integrator.h"

namespace pm {

// Traces one particle path. It owns exactly the paths L S+ ... E whose first vertex seen from the
// camera is not specular; the path tracer skips that class when light tracing is on, so the sum
// of the two images is unbiased.
void traceLightPath(const Scene& sc, const Waves& w, Sampler& s, int maxDepth, double norm, Splat splat, void* ctx) {
    if (sc.lights.empty() || sc.casterRadius <= 0) return;
    float total = 0;
    for (auto& l : sc.lights) total += l.power;
    float u = s.get1D() * total;
    size_t li = 0;
    while (li + 1 < sc.lights.size() && u >= sc.lights[li].power) u -= sc.lights[li++].power;
    const Light& light = sc.lights[li];
    Emission e;
    P2 a = s.get2D(), b = s.get2D();
    if (!sampleEmission(light, sc.geometry, a, b, sc.casterCenter, sc.casterRadius, w, e)) return;
    Spec beta = e.L * (dot(e.n, e.d) / (e.pdfPos * e.pdfDir * (light.power / total)));
    Ray ray{offsetPoint(e.p, e.n, e.d), e.d, kInf};
    int medium = sc.fog;
    bool spec = false;

    auto connect = [&](const V3& p, const V3* ng, const Frame* fr, const Bsdf* bsdf, const V3& lo, float g, bool inMedium) {
        float px, py, imp;
        V3 lp;
        if (!sc.camera.connect(p, s.get2D(), px, py, lp, imp)) return;
        V3 d = lp - p;
        float d2 = length2(d), dist = std::sqrt(d2);
        d = d / dist;
        Spec f;
        V3 o = p;
        if (inMedium) f = Spec(phaseHg(dot(ray.d, d), g));
        else {
            V3 l = fr->toLocal(d);
            if (l.z * dot(d, *ng) <= 0) return;
            // Adjoint correction for shading normals (Veach 1996).
            float corr = std::fabs(lo.z) * absDot(d, *ng) / std::max(1e-6f, std::fabs(l.z) * absDot(ray.d, *ng));
            f = bsdf->f(lo, l) * (std::fabs(l.z) * corr);
            o = offsetPoint(p, *ng, d);
        }
        if (f.black()) return;
        f *= visibility(sc, o, d, dist * 0.9998f, w);
        if (f.black()) return;
        Spec c = beta * f * float(imp / d2);
        if (medium >= 0) c *= mediumTransmittance(sc.media[medium], w, dist);
        if (!c.finite()) return;
        splat(ctx, px, py, specToXyz(c, w) * float(norm));
    };

    // A light path of k edges plus the camera edge has the same length as a k-bounce camera path.
    for (int depth = 0; depth + 1 < maxDepth; ++depth) {
        Hit hit;
        ray.tmax = kInf;
        bool found = sc.geometry.intersect(ray, hit);
        float t = found ? hit.t : kInf;
        if (medium >= 0) {
            const Medium& m = sc.media[medium];
            P2 um = m.scatters ? s.get2D() : P2{0, 0};
            Spec wt;
            bool scatter = sampleMedium(m, w, beta, t, um.x, um.y, wt);
            beta *= wt;
            if (beta.black()) return;
            if (scatter) {
                if (!spec) return;
                V3 p = ray.o + ray.d * t;
                connect(p, nullptr, nullptr, nullptr, V3(), m.g, true);
                V3 wi = samplePhaseHg(ray.d, m.g, s.get2D());
                ray = {p, wi, kInf};
                if (depth >= 4) {
                    float q = 0.8f;
                    if (s.get1D() >= q) return;
                    beta *= 1 / q;
                }
                continue;
            }
        }
        if (!found) return;
        Surface sf = sc.geometry.surface(ray, hit);
        const Prim& prim = sc.geometry.prims[hit.prim];
        const Material& mat = sc.materials[prim.material];
        if (mat.name == "_emitter") return;
        V3 wo = -ray.d;
        const bool thick = mat.type == MatType::Dielectric || mat.type == MatType::Bubble;
        V3 ns = sf.ns;
        if (!thick && dot(sf.ng, wo) < 0) { ns = -ns; sf.ng = -sf.ng; }
        if (dot(ns, wo) * dot(sf.ng, wo) <= 0) ns = sf.ng;
        Bsdf bsdf(mat, w, true);
        const bool delta = bsdf.delta();
        if (!delta && !spec) return;
        if (bsdf.needsSingleWavelength() && (beta[1] > 0 || beta[2] > 0 || beta[3] > 0)) {
            Spec one;
            one[0] = beta[0] * kWaves;
            beta = one;
        }
        Frame fr(ns);
        V3 lo = fr.toLocal(wo);
        if (!delta) connect(sf.p, &sf.ng, &fr, &bsdf, lo, 0, false);
        BsdfSample bs;
        float uc = s.get1D();
        P2 ub = s.get2D();
        if (!bsdf.sample(lo, uc, ub, bs)) return;
        if (delta && !bs.passThrough) spec = true;
        V3 wi = normalize(fr.toWorld(bs.wi));
        if (dot(wi, sf.ng) * bs.wi.z <= 0) return;
        Spec old = beta;
        beta *= bs.f;
        if (!delta || ns.x != sf.ng.x || ns.y != sf.ng.y) {
            float corr = std::fabs(lo.z) * absDot(wi, sf.ng) / std::max(1e-6f, std::fabs(bs.wi.z) * absDot(wo, sf.ng));
            beta *= std::min(corr, 20.0f);
        }
        if (bs.dispersed) {
            const bool single = beta[1] == 0 && beta[2] == 0 && beta[3] == 0;
            Spec one;
            one[0] = beta[0] * (single ? 1.0f : float(kWaves));
            beta = one;
        }
        if (!beta.finite() || beta.black()) return;
        if (bs.transmit) medium = dot(wi, sf.ng) < 0 ? mat.medium : sc.fog;
        ray = {offsetPoint(sf.p, sf.ng, wi), wi, kInf};
        if (depth >= 4) {
            float q = clampf(beta.maxValue() / std::max(1e-20f, old.maxValue()), 0.05f, 1.0f);
            if (q < 1) {
                if (s.get1D() >= q) return;
                beta *= 1 / q;
            }
        }
    }
}

}  // namespace pm
