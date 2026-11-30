#include "bsdf.h"
#include "fresnel.h"
#include "test.h"
using namespace pm;

namespace {
Waves gW = Waves::sample(0.37f);

Material make(MatType t, float alpha = 0) {
    Material m;
    m.type = t;
    m.alpha = alpha;
    return m;
}
// Hemispherical-directional albedo by BSDF sampling.
Spec albedo(const Material& m, const V3& wo, int n = 1 << 15, bool importance = false) {
    Bsdf b(m, gW, importance);
    Spec s;
    for (int i = 0; i < n; ++i) {
        Sampler smp(17, uint32_t(i));
        BsdfSample bs;
        float uc = smp.get1D();
        if (b.sample(wo, uc, smp.get2D(), bs)) s += bs.f * (1.0f / n);
    }
    return s;
}
// The same quantity by uniform sphere sampling of f, independent of sample() and pdf().
Spec albedoUniform(const Material& m, const V3& wo, int n = 1 << 18) {
    Bsdf b(m, gW, true);
    Spec s;
    for (int i = 0; i < n; ++i) {
        Sampler smp(18, uint32_t(i));
        P2 u = smp.get2D();
        V3 wi = sphericalDir(1 - 2 * u.x, 2 * kPi * u.y);
        s += b.f(wo, wi) * (std::fabs(wi.z) * 4 * kPi / n);
    }
    return s;
}
Material whiteMetal(float alpha) {
    Material m = make(MatType::Conductor, alpha);
    m.ior = Spd(0.0f);
    m.k = Spd(1e4f);  // reflectance one at every angle
    return m;
}
Material goldMat(float alpha) {
    Material m = make(MatType::Conductor, alpha);
    metalIor("gold", m.ior, m.k);
    return m;
}
Material glass(float alpha) { Material m = make(MatType::Dielectric, alpha); m.ior = Spd(1.5f); return m; }
Material coat(float alpha, float rho) {
    Material m = make(MatType::Coated, alpha);
    m.albedo = Spd(rho);
    m.finalize();
    return m;
}
const float kAngles[] = {0.98f, 0.7f, 0.4f, 0.15f};
}  // namespace

TEST(bsdf, "Fresnel dielectric: normal incidence, Brewster angle and total reflection") {
    CHECK_NEAR(fresnelDielectric(1, 1.5f), 0.04, 1e-6);
    CHECK_NEAR(fresnelDielectric(-1, 1.5f), 0.04, 1e-6);
    float th = std::atan(1.5f);  // at Brewster's angle only s-polarised light is reflected
    float tt = std::asin(std::sin(th) / 1.5f);
    float rs = std::sin(th - tt) / std::sin(th + tt);
    CHECK_NEAR(fresnelDielectric(std::cos(th), 1.5f), 0.5 * rs * rs, 1e-6);
    float crit = std::asin(1 / 1.5f);
    CHECK_NEAR(fresnelDielectric(-std::cos(crit + 0.01f), 1.5f), 1, 0);
    CHECK(fresnelDielectric(-std::cos(crit - 0.01f), 1.5f) < 1);
}
TEST(bsdf, "Fresnel matches the sine and tangent laws and Stokes reversal") {
    for (float deg : {10.f, 30.f, 50.f, 70.f, 85.f}) {
        float ti = radians(deg), tt = std::asin(std::sin(ti) / 1.7f);
        float s = std::sin(ti - tt) / std::sin(ti + tt), p = std::tan(ti - tt) / std::tan(ti + tt);
        CHECK_NEAR(fresnelDielectric(std::cos(ti), 1.7f), 0.5 * (s * s + p * p), 1e-5);
        CHECK_NEAR(fresnelDielectric(-std::cos(tt), 1.7f), fresnelDielectric(std::cos(ti), 1.7f), 2e-5);
    }
}
TEST(bsdf, "Fresnel conductor: normal incidence formula and the k = 0 limit") {
    for (auto [n, k] : {std::pair{0.2f, 3.0f}, {1.2f, 7.0f}, {1.47f, 1.95f}})
        CHECK_NEAR(fresnelConductor(1, n, k), ((n - 1) * (n - 1) + k * k) / ((n + 1) * (n + 1) + k * k), 1e-5);
    for (float c : kAngles) CHECK_NEAR(fresnelConductor(c, 1.5f, 0), fresnelDielectric(c, 1.5f), 1e-5);
}
TEST(bsdf, "gold reflects red over blue, aluminium is neutral") {
    Spd n, k;
    metalIor("gold", n, k);
    CHECK(fresnelConductor(1, n.at(650), k.at(650)) > 0.93f);
    CHECK(fresnelConductor(1, n.at(450), k.at(450)) < 0.45f);
    metalIor("aluminium", n, k);
    CHECK_NEAR(fresnelConductor(1, n.at(450), k.at(450)), 0.92, 0.02);
    CHECK_NEAR(fresnelConductor(1, n.at(600), k.at(600)), 0.91, 0.02);
}
TEST(bsdf, "thin film: vanishing thickness, half-wave absentee and quarter-wave cancellation") {
    for (float c : kAngles) {
        CHECK_NEAR(fresnelFilm(c, 1, 1.34f, 1.5f, 0, 0, 550), fresnelDielectric(c, 1.5f), 2e-5);
        CHECK_NEAR(fresnelFilm(c, 1, 2.3f, 1.2f, 7, 0, 550), fresnelConductor(c, 1.2f, 7), 2e-5);
        // From inside glass, including beyond the critical angle.
        CHECK_NEAR(fresnelFilm(c, 1.5f, 1.34f, 1, 0, 0, 550), fresnelDielectric(-c, 1.5f), 2e-4);
    }
    CHECK_NEAR(fresnelFilm(1, 1, 1.38f, 1.5f, 0, 550 / (2 * 1.38f), 550), 0.04, 1e-5);
    float nf = std::sqrt(1.5f);
    CHECK_NEAR(fresnelFilm(1, 1, nf, 1.5f, 0, 550 / (4 * nf), 550), 0, 1e-6);
    CHECK_NEAR(fresnelFilm(1, 1, 1.34f, 1, 0, 1e-3f, 550), 0, 1e-6);  // a black soap film
    // The quarter-wave bubble has the textbook maximum ((n^2-1)/(n^2+1))^2.
    float n2 = 1.34f * 1.34f;
    CHECK_NEAR(fresnelFilm(1, 1, 1.34f, 1, 0, 550 / (4 * 1.34f), 550), sqr((n2 - 1) / (n2 + 1)), 1e-5);
}
TEST(bsdf, "thin film reflectance is symmetric front to back for lossless layers") {
    for (float c : kAngles) {
        float ct = std::sqrt(1 - (1 - c * c) / (1.5f * 1.5f));
        CHECK_NEAR(fresnelFilm(c, 1, 1.9f, 1.5f, 0, 300, 520), fresnelFilm(ct, 1.5f, 1.9f, 1, 0, 300, 520), 1e-4);
    }
}
TEST(bsdf, "white furnace: Lambert") {
    Material m = make(MatType::Diffuse);
    m.albedo = Spd(1.0f);
    for (float c : kAngles) for (float v : albedo(m, sphericalDir(c, 0.3f)).v) CHECK_NEAR(v, 1, 1e-4);
}
TEST(bsdf, "white furnace: smooth and filmed dielectric, bubble") {
    Material g = glass(0), f = glass(0), b = make(MatType::Bubble);
    f.filmNm = 350;
    b.filmNm = 420;
    for (float c : kAngles)
        for (float sgn : {1.f, -1.f}) {
            V3 wo = sphericalDir(c, 1.0f);
            wo.z *= sgn;
            for (const Material& m : {g, f}) for (float v : albedo(m, wo, 1 << 14, true).v) CHECK_NEAR(v, 1, 0.01);
            for (float v : albedo(b, wo, 1 << 14).v) CHECK_NEAR(v, 1, 0.01);
        }
}
TEST(bsdf, "white furnace: rough conductor with multiple scattering returns all energy") {
    for (float a : {0.05f, 0.2f, 0.5f, 0.9f})
        for (float c : kAngles)
            for (float v : albedo(whiteMetal(a), sphericalDir(c, 0.5f)).v) CHECK_NEAR(v, 1, 0.02);
}
TEST(bsdf, "white furnace: rough dielectric never gains and is near lossless when almost smooth") {
    for (float a : {0.05f, 0.2f, 0.5f})
        for (float c : kAngles)
            for (float sgn : {1.f, -1.f}) {
                V3 wo = sphericalDir(c, 0.5f);
                wo.z *= sgn;
                float v = albedo(glass(a), wo, 1 << 15, true)[0];
                CHECK(v < 1.01f);
                CHECK(v > (a <= 0.05f ? 0.9f : 0.62f));  // single scattering only, so rough interfaces lose energy
            }
}
TEST(bsdf, "white furnace: coated diffuse with a white base") {
    for (float a : {0.01f, 0.1f, 0.4f})
        for (float c : kAngles) {
            float v = albedo(coat(a, 1), sphericalDir(c, 0.5f))[0];
            CHECK(v < 1.02f);
            CHECK(v > (a <= 0.01f ? 0.95f : 0.64f));  // single scattering coat loses energy at grazing angles
            CHECK(albedo(coat(a, 0.2f), sphericalDir(c, 0.5f))[0] < v);
        }
}
TEST(bsdf, "energy conservation: absorbing metal reflects less than one") {
    for (float a : {0.1f, 0.4f, 0.8f})
        for (float c : kAngles)
            for (float v : albedo(goldMat(a), sphericalDir(c, 0.5f)).v) { CHECK(v < 1.0f); CHECK(v > 0.1f); }
}
TEST(bsdf, "sampled albedo equals uniformly integrated albedo") {
    for (float c : {0.9f, 0.5f}) {
        V3 wo = sphericalDir(c, 0.7f);
        for (const Material& m : {goldMat(0.3f), coat(0.3f, 0.6f), glass(0.4f)}) {
            float a = albedo(m, wo, 1 << 16, true)[0], b = albedoUniform(m, wo)[0];
            CHECK_NEAR(a, b, 0.01);
        }
    }
}
TEST(bsdf, "pdf integrates to the fraction of successful samples") {
    for (const Material& m : {make(MatType::Diffuse), goldMat(0.3f), coat(0.3f, 0.5f), glass(0.3f)}) {
        Bsdf b(m, gW);
        V3 wo = sphericalDir(0.6f, 0.2f);
        const int n = 1 << 18;
        double s = 0, ok = 0;
        for (int i = 0; i < n; ++i) {
            Sampler smp(3, uint32_t(i));
            P2 u = smp.get2D();
            s += b.pdf(wo, sphericalDir(1 - 2 * u.x, 2 * kPi * u.y)) * 4 * kPi / n;
            BsdfSample bs;
            float uc = smp.get1D();
            if (b.sample(wo, uc, smp.get2D(), bs)) ok += 1.0 / n;
        }
        CHECK_NEAR(s, ok, 0.01);
    }
}
TEST(bsdf, "reciprocity of every reflective lobe and scaled reciprocity of transmission") {
    const Material ms[] = {make(MatType::Diffuse), goldMat(0.2f), goldMat(0.7f), coat(0.1f, 0.5f), glass(0.3f)};
    for (const Material& m : ms) {
        Bsdf b(m, gW);
        for (int i = 0; i < 400; ++i) {
            Sampler s(11, uint32_t(i));
            P2 u = s.get2D(), v = s.get2D();
            V3 a = sphericalDir(1 - 2 * u.x, 2 * kPi * u.y), c = sphericalDir(1 - 2 * v.x, 2 * kPi * v.y);
            if (m.type != MatType::Dielectric) { a.z = std::fabs(a.z); c.z = std::fabs(c.z); }
            if (std::fabs(a.z) < 0.02f || std::fabs(c.z) < 0.02f) continue;
            // Radiance is compressed by eta^2 on refraction, so n(wi side)^2 f(wo, wi) is symmetric.
            auto n2 = [](const V3& w) { return w.z > 0 ? 1.0f : 1.5f * 1.5f; };
            float fa = b.f(a, c)[0], fc = b.f(c, a)[0];
            if (a.z * c.z < 0) { fa *= n2(c); fc *= n2(a); }
            CHECK_NEAR(fa, fc, 2e-3f * std::max(0.05f, std::max(fa, fc)));
        }
    }
}
TEST(bsdf, "GGX normal distribution is normalised") {
    for (float a : {0.1f, 0.4f, 1.0f}) {
        double s = 0;
        const int n = 20000;
        for (int i = 0; i < n; ++i) {
            float th = (i + 0.5f) / n * kPi / 2;
            s += ggxD(V3(std::sin(th), 0, std::cos(th)), a) * std::cos(th) * std::sin(th) * 2 * kPi * (kPi / 2) / n;
        }
        CHECK_NEAR(s, 1, 2e-3);
    }
}
TEST(bsdf, "Snell's law holds for refracted directions") {
    for (float deg : {5.f, 25.f, 60.f, 88.f}) {
        V3 wo(std::sin(radians(deg)), 0, std::cos(radians(deg))), wt;
        CHECK(refract(wo, V3(0, 0, 1), 1.62f, wt, nullptr));
        CHECK_NEAR(-wt.x * 1.62f, wo.x, 1e-6);
        CHECK_NEAR(length(wt), 1, 1e-6);
    }
    V3 wt;
    CHECK(!refract(V3(0.9f, 0, -std::sqrt(0.19f)), V3(0, 0, 1), 1.62f, wt, nullptr));
}
