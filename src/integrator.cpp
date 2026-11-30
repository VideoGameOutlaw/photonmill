#include "integrator.h"

namespace pm {

Spec mediumTransmittance(const Medium& m, const Waves& w, float t) {
    if (std::isinf(t)) {
        Spec st = m.sigmaA.eval(w) + m.sigmaS.eval(w), r;
        for (int i = 0; i < kWaves; ++i) r[i] = st[i] > 0 ? 0.0f : 1.0f;
        return r;
    }
    return expNeg((m.sigmaA.eval(w) + m.sigmaS.eval(w)) * t);
}

bool sampleMedium(const Medium& m, const Waves& w, const Spec& beta, float& t, float u, float uc, Spec& weight) {
    if (!m.scatters) {
        weight = mediumTransmittance(m, w, t);
        return false;
    }
    Spec ss = m.sigmaS.eval(w), st = ss + m.sigmaA.eval(w);
    // One-sample MIS over the wavelengths that are still alive.
    int act[kWaves], n = 0;
    for (int i = 0; i < kWaves; ++i) if (beta[i] > 0) act[n++] = i;
    if (n == 0) { weight = Spec(); return false; }
    float sc = st[act[std::min(n - 1, int(uc * n))]];
    float d = sc > 0 ? -std::log1p(-u) / sc : kInf;
    const bool hit = d < t;
    if (hit) t = d;
    Spec tr = std::isinf(t) ? Spec(0) : expNeg(st * t);
    float pdf = 0;
    for (int k = 0; k < n; ++k) pdf += (hit ? st[act[k]] * tr[act[k]] : tr[act[k]]) / n;
    weight = pdf > 0 ? (hit ? ss * tr / pdf : tr / pdf) : Spec();
    return hit;
}

float phaseHg(float c, float g) {
    float d = 1 + g * g - 2 * g * c;
    return (1 - g * g) / (4 * kPi * d * safeSqrt(d));
}
V3 samplePhaseHg(const V3& dir, float g, P2 u) {
    float c;
    if (std::fabs(g) < 1e-3f) c = 1 - 2 * u.x;
    else {
        float q = (1 - g * g) / (1 - g + 2 * g * u.x);
        c = clampf((1 + g * g - q * q) / (2 * g), -1, 1);
    }
    return Frame(dir).toWorld(sphericalDir(c, 2 * kPi * u.y));
}

Spec visibility(const Scene& sc, const V3& o, const V3& d, float dist, const Waves& w) {
    if (!sc.hasBubbles) return Spec(sc.geometry.occluded(o, d, dist) ? 0.0f : 1.0f);
    Spec tr(1);
    Ray ray{o, d, dist};
    for (int i = 0; i < 64; ++i) {
        Hit hit;
        const float limit = ray.tmax;
        if (!sc.geometry.intersect(ray, hit)) return tr;
        const Material& m = sc.materials[sc.geometry.prims[hit.prim].material];
        if (m.type != MatType::Bubble) return Spec();
        Surface sf = sc.geometry.surface(ray, hit);
        tr *= Bsdf(m, w).bubbleTransmittance(dot(d, sf.ns));
        ray = {offsetPoint(sf.p, sf.ng, d), d, limit - hit.t};
    }
    return Spec();
}

// Picks one light and returns an unshadowed direct sample.
static bool sampleDirect(const Scene& sc, const V3& p, float uSel, P2 u, const Waves& w, LightSample& ls) {
    int n = sc.lightCount();
    if (n == 0) return false;
    int k = 0;
    while (k + 1 < n && uSel >= sc.lightCdf[k]) ++k;
    if (k < int(sc.lights.size())) {
        if (!sampleLight(sc.lights[k], sc.geometry, p, u, w, ls)) return false;
    } else {
        ls.wi = sc.env.sample(u, ls.pdf);
        ls.dist = kInf;
        if (ls.pdf <= 0) return false;
        ls.L = sc.env.eval(ls.wi, w);
    }
    ls.pdf *= sc.pickProbability(k);
    return true;
}

Spec tracePath(const Scene& sc, Ray ray, const Waves& w, Sampler& s, const PathOptions& opt, Features* feat) {
    Spec L, beta(1);
    int medium = sc.fog;
    bool lastDelta = true, sawDiffuse = false, firstDiffuse = false, firstVertex = true;
    float prevPdf = 0;
    V3 prevP = ray.o;
    const int nLights = sc.lightCount();

    auto add = [&](Spec c) {
        if (!c.finite()) return;
        if (opt.clamp > 0 && sawDiffuse) {
            float a = c.average();
            if (a > opt.clamp) c *= opt.clamp / a;
        }
        L += c;
    };
    auto shadowTr = [&](float dist) { return medium >= 0 ? mediumTransmittance(sc.media[medium], w, dist) : Spec(1); };

    for (int depth = 0; depth < opt.maxDepth; ++depth) {
        Hit hit;
        ray.tmax = kInf;
        const bool found = sc.geometry.intersect(ray, hit);
        float t = found ? hit.t : kInf;
        if (medium >= 0) {
            const Medium& m = sc.media[medium];
            P2 um = m.scatters ? s.get2D() : P2{0, 0};
            Spec wt;
            const bool scatter = sampleMedium(m, w, beta, t, um.x, um.y, wt);
            beta *= wt;
            if (beta.black()) break;
            if (scatter) {
                V3 p = ray.o + ray.d * t;
                if (firstVertex) firstDiffuse = true;
                firstVertex = false;
                if (feat && !feat->set) {
                    // Guide the denoiser with the surface behind the haze: the scatter point is random.
                    feat->set = true;
                    feat->position = ray.o + ray.d * (found ? hit.t : 1e3f);
                    feat->normal = -ray.d;
                    if (found) {
                        Surface bg = sc.geometry.surface(ray, hit);
                        feat->normal = dot(bg.ns, ray.d) > 0 ? -bg.ns : bg.ns;
                        feat->material = sc.geometry.prims[hit.prim].material;
                    }
                }
                if (opt.strategy != Strategy::BsdfOnly) {
                    LightSample ls;
                    float sel = s.get1D();
                    P2 ul = s.get2D();
                    if (sampleDirect(sc, p, sel, ul, w, ls)) {
                        Spec vis = visibility(sc, p, ls.wi, ls.dist * 0.9998f, w);
                        float ph = phaseHg(dot(ray.d, ls.wi), m.g);
                        float wm = opt.strategy == Strategy::Mis ? powerHeuristic(ls.pdf, ph) : 1;
                        add(beta * ls.L * vis * shadowTr(ls.dist) * (ph * wm / ls.pdf));
                    }
                }
                sawDiffuse = true;
                V3 wi = samplePhaseHg(ray.d, m.g, s.get2D());
                prevPdf = phaseHg(dot(ray.d, wi), m.g);
                prevP = p;
                lastDelta = false;
                ray = {p, wi, kInf};
                if (depth >= 3) {
                    float q = clampf(beta.maxValue(), 0.05f, 0.98f);
                    if (s.get1D() >= q) break;
                    beta *= 1 / q;
                }
                continue;
            }
        }
        if (!found) {
            if (sc.env.present) {
                float wm = 1;
                if (!lastDelta) {
                    if (opt.strategy == Strategy::LightOnly) wm = 0;
                    else if (opt.strategy == Strategy::Mis) wm = powerHeuristic(prevPdf, sc.env.pdf(ray.d) * sc.pickProbability(nLights - 1));
                }
                if (wm > 0) add(beta * sc.env.eval(ray.d, w) * wm);
            }
            break;
        }
        Surface sf = sc.geometry.surface(ray, hit);
        const Prim& prim = sc.geometry.prims[hit.prim];
        if (prim.light >= 0) {
            const Light& l = sc.lights[prim.light];
            Spec e = emitted(l, sf.ng, -ray.d, w);
            if (!e.black()) {
                float wm = 1;
                if (!lastDelta) {
                    if (opt.strategy == Strategy::LightOnly) wm = 0;
                    else if (opt.strategy == Strategy::Mis)
                        wm = powerHeuristic(prevPdf, lightPdf(l, sc.geometry, prevP, sf.p, sf.ng, ray.d, length(sf.p - prevP)) * sc.pickProbability(prim.light));
                } else if (opt.lightTracing && sawDiffuse && firstDiffuse) wm = 0;
                if (wm > 0) add(beta * e * wm);
            }
        }
        const Material& mat = sc.materials[prim.material];
        if (mat.name == "_emitter") {
            if (feat && !feat->set) { feat->set = true; feat->position = sf.p; feat->normal = sf.ns; feat->material = prim.material; }
            break;
        }
        V3 wo = -ray.d;
        const bool thick = mat.type == MatType::Dielectric || mat.type == MatType::Bubble;
        V3 ns = sf.ns;
        if (!thick && dot(sf.ng, wo) < 0) { ns = -ns; sf.ng = -sf.ng; }
        if (dot(ns, wo) * dot(sf.ng, wo) <= 0) ns = sf.ng;
        Bsdf bsdf(mat, w);
        if (bsdf.needsSingleWavelength() && (beta[1] > 0 || beta[2] > 0 || beta[3] > 0)) {
            Spec one;
            one[0] = beta[0] * kWaves;
            beta = one;
        }
        Frame fr(ns);
        V3 lo = fr.toLocal(wo);
        const bool delta = bsdf.delta();
        if (feat && !feat->set && (!delta || depth + 1 >= opt.maxDepth)) {
            feat->set = true;
            feat->normal = ns;
            feat->position = sf.p;
            feat->material = prim.material;
        }
        if (!delta) {
            if (firstVertex) firstDiffuse = true;
            if (opt.strategy != Strategy::BsdfOnly) {
                LightSample ls;
                float sel = s.get1D();
                P2 ul = s.get2D();
                if (sampleDirect(sc, sf.p, sel, ul, w, ls)) {
                    V3 li = fr.toLocal(ls.wi);
                    Spec f = bsdf.f(lo, li) * std::fabs(li.z);
                    const bool side = dot(ls.wi, sf.ng) * li.z > 0;
                    if (side && !f.black()) {
                        V3 o = offsetPoint(sf.p, sf.ng, ls.wi);
                        Spec vis = visibility(sc, o, ls.wi, ls.dist * 0.9998f, w);
                        if (!vis.black()) {
                            float wm = opt.strategy == Strategy::Mis ? powerHeuristic(ls.pdf, bsdf.pdf(lo, li)) : 1;
                            add(beta * f * ls.L * vis * shadowTr(ls.dist) * (wm / ls.pdf));
                        }
                    }
                }
            }
            sawDiffuse = true;
        }
        BsdfSample bs;
        float uc = s.get1D();
        P2 ub = s.get2D();
        if (!bsdf.sample(lo, uc, ub, bs)) break;
        V3 wi = normalize(fr.toWorld(bs.wi));
        if (dot(wi, sf.ng) * bs.wi.z <= 0) break;
        beta *= bs.f;
        if (bs.dispersed) {
            Spec one;
            const bool single = beta[1] == 0 && beta[2] == 0 && beta[3] == 0;
            one[0] = beta[0] * (single ? 1.0f : float(kWaves));
            beta = one;
        }
        if (!beta.finite() || beta.black()) break;
        if (bs.passThrough) {
            // An undeviated film crossing is not a scattering event for MIS or path classes.
            ray = {offsetPoint(sf.p, sf.ng, wi), wi, kInf};
            continue;
        }
        firstVertex = false;
        lastDelta = bs.delta;
        prevPdf = bs.pdf;
        prevP = sf.p;
        if (bs.transmit) medium = dot(wi, sf.ng) < 0 ? mat.medium : sc.fog;
        ray = {offsetPoint(sf.p, sf.ng, wi), wi, kInf};
        if (depth >= 3) {
            float q = clampf(beta.maxValue(), 0.05f, 0.98f);
            if (s.get1D() >= q) break;
            beta *= 1 / q;
        }
    }
    return L;
}

}  // namespace pm
