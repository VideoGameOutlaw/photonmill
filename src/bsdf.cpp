#include "bsdf.h"
#include "fresnel.h"

namespace pm {

void Material::finalize() {
    dispersive = (type == MatType::Dielectric) && !ior.constant();
    if (type == MatType::Coated) {
        alpha = std::max(alpha, 4e-4f);
        fdrInt = internalDiffuseFresnel(ior.at(560));
    }
}
bool Material::isDelta() const {
    if (type == MatType::Bubble) return true;
    return (type == MatType::Conductor || type == MatType::Dielectric) && alpha < kDeltaAlpha;
}

float ggxD(const V3& m, float a) {
    if (m.z <= 0) return 0;
    float c2 = m.z * m.z, a2 = a * a;
    float s2 = m.x * m.x + m.y * m.y;
    float d = c2 + s2 / a2;
    return 1 / (kPi * a2 * d * d);
}
float ggxLambda(const V3& w, float a) {
    float c2 = w.z * w.z, s2 = w.x * w.x + w.y * w.y;
    if (c2 <= 0) return 1e20f;
    return 0.5f * (std::sqrt(1 + a * a * s2 / c2) - 1);
}
float ggxG1(const V3& w, float a) { return 1 / (1 + ggxLambda(w, a)); }
float ggxG2(const V3& o, const V3& i, float a) { return 1 / (1 + ggxLambda(o, a) + ggxLambda(i, a)); }
V3 ggxSampleVisible(const V3& wo, float a, float u1, float u2) {
    V3 wh = normalize(V3(a * wo.x, a * wo.y, wo.z));
    if (wh.z < 0) wh = -wh;
    V3 t1 = wh.z < 0.99999f ? normalize(cross(V3(0, 0, 1), wh)) : V3(1, 0, 0);
    V3 t2 = cross(wh, t1);
    float px, py;
    sampleDisk(u1, u2, px, py);
    float h = safeSqrt(1 - px * px);
    py = lerpf(h, py, 0.5f * (1 + wh.z));
    float pz = safeSqrt(1 - px * px - py * py);
    V3 n = t1 * px + t2 * py + wh * pz;
    return normalize(V3(a * n.x, a * n.y, std::max(1e-6f, n.z)));
}
float ggxVisiblePdf(const V3& wo, const V3& m, float a) {
    return wo.z == 0 ? 0 : ggxG1(wo, a) * absDot(wo, m) * ggxD(m, a) / std::fabs(wo.z);
}

// Energy tables for the Kulla-Conty multiple scattering term.
namespace {
constexpr int kT = 32;
struct AlbedoTable {
    float e[kT][kT];
    float avg[kT];
    AlbedoTable() {
        for (int ai = 0; ai < kT; ++ai) {
            float a = std::max(1e-3f, float(ai) / (kT - 1));
            for (int mi = 0; mi < kT; ++mi) {
                float mu = std::max(2e-3f, float(mi) / (kT - 1));
                V3 wo = sphericalDir(mu, 0);
                const int n = 1024;
                double s = 0;
                for (uint32_t i = 0; i < uint32_t(n); ++i) {
                    V3 m = ggxSampleVisible(wo, a, toUnit(sobol0(i)), toUnit(sobol1(i)));
                    V3 wi = reflect(wo, m);
                    if (wi.z > 0) s += ggxG2(wo, wi, a) / ggxG1(wo, a);
                }
                e[ai][mi] = std::min(1.0f, float(s / n));
            }
            double s = 0;
            const int n = 512;
            for (int i = 0; i < n; ++i) {
                float mu = (i + 0.5f) / n, x = mu * (kT - 1);
                int k = std::min(int(x), kT - 2);
                s += 2 * mu * lerpf(e[ai][k], e[ai][k + 1], x - k) / n;
            }
            avg[ai] = float(s);
        }
    }
};
const AlbedoTable& table() {
    static const AlbedoTable t;
    return t;
}
}  // namespace
float ggxAlbedo(float mu, float alpha) {
    const auto& t = table();
    float x = clampf(mu, 0, 1) * (kT - 1), y = clampf(alpha, 0, 1) * (kT - 1);
    int i = std::min(int(x), kT - 2), j = std::min(int(y), kT - 2);
    return lerpf(lerpf(t.e[j][i], t.e[j][i + 1], x - i), lerpf(t.e[j + 1][i], t.e[j + 1][i + 1], x - i), y - j);
}
float ggxAverageAlbedo(float alpha) {
    const auto& t = table();
    float y = clampf(alpha, 0, 1) * (kT - 1);
    int j = std::min(int(y), kT - 2);
    return lerpf(t.avg[j], t.avg[j + 1], y - j);
}

Bsdf::Bsdf(const Material& m, const Waves& w, bool importance)
    : m_(m), w_(w), importance_(importance), delta_(m.isDelta()), albedo_(m.albedo.eval(w)), n_(m.ior.eval(w)) {
    if (m.type == MatType::Conductor) k_ = m.k.eval(w);
    if (m.filmNm > 0 || m.type == MatType::Bubble) filmN_ = m.filmIor.eval(w);
}

// Reflectance at all carried wavelengths. cosI < 0 means arriving from inside a dielectric.
Spec Bsdf::fresnel(float c) const {
    Spec r;
    for (int i = 0; i < kWaves; ++i) {
        float n = n_[i], l = w_.lambda[i];
        switch (m_.type) {
            case MatType::Conductor:
                r[i] = m_.filmNm > 0 ? fresnelFilm(c, 1, filmN_[i], n, k_[i], m_.filmNm, l) : fresnelConductor(c, n, k_[i]);
                break;
            case MatType::Bubble: r[i] = fresnelFilm(c, 1, filmN_[i], 1, 0, m_.filmNm, l); break;
            default:
                if (m_.filmNm > 0)
                    r[i] = c > 0 ? fresnelFilm(c, 1, filmN_[i], n, 0, m_.filmNm, l) : fresnelFilm(c, n, filmN_[i], 1, 0, m_.filmNm, l);
                else r[i] = fresnelDielectric(c, n);
        }
    }
    return r;
}

// Cosine-weighted average of Schlick's curve from the normal incidence value.
static Spec averageFresnel(const Spec& f0) { return f0 * (20.0f / 21.0f) + Spec(1.0f / 21.0f); }

Spec Bsdf::roughConductor(const V3& wo, const V3& wi) const {
    if (wo.z <= 0 || wi.z <= 0) return Spec();
    V3 h = normalize(wo + wi);
    float a = m_.alpha;
    Spec ss = fresnel(dot(wo, h)) * (ggxD(h, a) * ggxG2(wo, wi, a) / (4 * wo.z * wi.z));
    float eo = ggxAlbedo(wo.z, a), ei = ggxAlbedo(wi.z, a), ea = ggxAverageAlbedo(a);
    if (ea < 0.9999f) {
        Spec fav = averageFresnel(fresnel(1));
        Spec fms;
        for (int i = 0; i < kWaves; ++i) fms[i] = fav[i] * fav[i] * ea / (1 - fav[i] * (1 - ea));
        ss += fms * ((1 - eo) * (1 - ei) / (kPi * (1 - ea)));
    }
    return ss;
}
float Bsdf::conductorSpecWeight(const V3& wo) const { return clampf(ggxAlbedo(std::fabs(wo.z), m_.alpha), 0.1f, 1.0f); }
float Bsdf::coatSpecWeight(const V3& wo) const {
    float fr = fresnelDielectric(std::fabs(wo.z), n_[0]);
    float d = (1 - fr) * std::max(0.05f, albedo_.average());
    return clampf(fr / (fr + d), 0.1f, 0.9f);
}

// Half vector of a refracting pair, oriented to +z. Returns false for degenerate pairs.
static bool refractHalf(const V3& wo, const V3& wi, float eta, V3& m, float& etap) {
    etap = wo.z > 0 ? eta : 1 / eta;
    m = wi * etap + wo;
    if (length2(m) == 0) return false;
    m = normalize(m);
    if (m.z < 0) m = -m;
    return dot(m, wi) * wi.z >= 0 && dot(m, wo) * wo.z >= 0;
}

Spec Bsdf::f(const V3& wo, const V3& wi) const {
    if (delta_) return Spec();
    switch (m_.type) {
        case MatType::Diffuse: return wo.z > 0 && wi.z > 0 ? albedo_ * kInvPi : Spec();
        case MatType::Conductor: return roughConductor(wo, wi);
        case MatType::Coated: {
            if (wo.z <= 0 || wi.z <= 0) return Spec();
            V3 h = normalize(wo + wi);
            float eta = n_[0], a = m_.alpha;
            float spec = fresnelDielectric(dot(wo, h), eta) * ggxD(h, a) * ggxG2(wo, wi, a) / (4 * wo.z * wi.z);
            float t = (1 - fresnelDielectric(wo.z, eta)) * (1 - fresnelDielectric(wi.z, eta)) / (kPi * eta * eta);
            Spec r;
            for (int i = 0; i < kWaves; ++i) r[i] = spec + albedo_[i] * t / (1 - albedo_[i] * m_.fdrInt);
            return r;
        }
        case MatType::Dielectric: {
            if (wo.z == 0 || wi.z == 0) return Spec();
            float a = m_.alpha;
            if (wo.z * wi.z > 0) {
                V3 m = normalize(wo + wi);
                if (m.z < 0) m = -m;
                return fresnel(dot(wo, m)) * std::fabs(ggxD(m, a) * ggxG2(wo, wi, a) / (4 * wi.z * wo.z));
            }
            V3 m;
            float etap;
            if (!refractHalf(wo, wi, n_[0], m, etap)) return Spec();
            float den = sqr(dot(wi, m) + dot(wo, m) / etap) * wi.z * wo.z;
            float v = ggxD(m, a) * ggxG2(wo, wi, a) * std::fabs(dot(wi, m) * dot(wo, m) / den);
            if (!importance_) v /= etap * etap;
            return (Spec(1) - fresnel(dot(wo, m))) * v;
        }
        default: return Spec();
    }
}

float Bsdf::heroFresnel(float c) const { return clampf(fresnel(c)[0], 0, 1); }

float Bsdf::pdf(const V3& wo, const V3& wi) const {
    if (delta_) return 0;
    float a = m_.alpha;
    switch (m_.type) {
        case MatType::Diffuse: return wo.z > 0 && wi.z > 0 ? wi.z * kInvPi : 0;
        case MatType::Conductor:
        case MatType::Coated: {
            if (wo.z <= 0 || wi.z <= 0) return 0;
            V3 h = normalize(wo + wi);
            float ps = m_.type == MatType::Conductor ? conductorSpecWeight(wo) : coatSpecWeight(wo);
            return ps * ggxVisiblePdf(wo, h, a) / (4 * std::max(1e-9f, dot(wo, h))) + (1 - ps) * wi.z * kInvPi;
        }
        case MatType::Dielectric: {
            if (wo.z == 0 || wi.z == 0) return 0;
            V3 up = wo.z > 0 ? wo : -wo;
            if (wo.z * wi.z > 0) {
                V3 m = normalize(wo + wi);
                if (m.z < 0) m = -m;
                return heroFresnel(dot(wo, m)) * ggxVisiblePdf(up, m, a) / (4 * std::max(1e-9f, absDot(wo, m)));
            }
            V3 m;
            float etap;
            if (!refractHalf(wo, wi, n_[0], m, etap)) return 0;
            float jac = absDot(wi, m) / sqr(dot(wi, m) + dot(wo, m) / etap);
            return (1 - heroFresnel(dot(wo, m))) * ggxVisiblePdf(wo, m, a) * jac;
        }
        default: return 0;
    }
}

bool Bsdf::sample(const V3& wo, float uc, P2 u, BsdfSample& s) const {
    s = BsdfSample();
    float a = m_.alpha;
    switch (m_.type) {
        case MatType::Diffuse:
            if (wo.z <= 0) return false;
            s.wi = sampleCosine(u.x, u.y);
            s.pdf = s.wi.z * kInvPi;
            if (s.pdf <= 0) return false;
            s.f = albedo_;
            return true;
        case MatType::Conductor:
            if (wo.z <= 0) return false;
            if (delta_) {
                s.wi = V3(-wo.x, -wo.y, wo.z);
                s.f = fresnel(wo.z);
                s.pdf = 1;
                s.delta = true;
                return true;
            }
            [[fallthrough]];
        case MatType::Coated: {
            if (wo.z <= 0) return false;
            float ps = m_.type == MatType::Conductor ? conductorSpecWeight(wo) : coatSpecWeight(wo);
            if (uc < ps) {
                V3 h = ggxSampleVisible(wo, a, u.x, u.y);
                s.wi = reflect(wo, h);
            } else s.wi = sampleCosine(u.x, u.y);
            if (s.wi.z <= 0) return false;
            s.pdf = pdf(wo, s.wi);
            if (!(s.pdf > 0)) return false;
            s.f = f(wo, s.wi) * (s.wi.z / s.pdf);
            return true;
        }
        case MatType::Bubble: {
            Spec r = fresnel(std::fabs(wo.z));
            float p = clampf(r[0], 0.05f, 0.95f);
            s.delta = true;
            s.pdf = 1;
            if (uc < p) {
                s.wi = V3(-wo.x, -wo.y, wo.z);
                s.f = r / p;
            } else {
                s.wi = -wo;
                s.f = (Spec(1) - r) / (1 - p);
                s.passThrough = true;
            }
            return true;
        }
        case MatType::Dielectric: {
            if (wo.z == 0) return false;
            if (delta_) {
                Spec r = fresnel(wo.z);
                float p = clampf(r[0], 0, 1);
                s.delta = true;
                s.pdf = 1;
                if (uc < p) {
                    s.wi = V3(-wo.x, -wo.y, wo.z);
                    s.f = r / p;
                    return true;
                }
                float etap;
                if (!refract(wo, V3(0, 0, 1), n_[0], s.wi, &etap)) return false;
                s.f = (Spec(1) - r) / (1 - p);
                if (!importance_) s.f = s.f / (etap * etap);
                s.transmit = true;
                s.dispersed = m_.dispersive;
                return true;
            }
            V3 up = wo.z > 0 ? wo : -wo;
            V3 m = ggxSampleVisible(up, a, u.x, u.y);
            float p = heroFresnel(dot(wo, m));
            if (uc < p) {
                s.wi = reflect(wo, m);
                if (s.wi.z * wo.z <= 0) return false;
            } else {
                float etap;
                if (!refract(wo, m, n_[0], s.wi, &etap) || s.wi.z * wo.z >= 0) return false;
                s.wi = normalize(s.wi);
                s.transmit = true;
            }
            s.pdf = pdf(wo, s.wi);
            if (!(s.pdf > 0)) return false;
            s.f = f(wo, s.wi) * (std::fabs(s.wi.z) / s.pdf);
            return s.f.finite();
        }
    }
    return false;
}

}  // namespace pm
