#include "bsdf.h"
#include "fresnel.h"
#include "sampler.h"
#include "spectrum.h"
#include "test.h"
#include <set>
using namespace pm;

TEST(spectrum, "CIE y integrates to the standard 106.857") {
    double s = 0;
    for (int l = 360; l < 830; ++l) s += cieXyz(l + 0.5f).y;
    CHECK_NEAR(s, kCieYIntegral, 0.5);
}
TEST(spectrum, "D65 and equal energy white points") {
    V3 c = spdToXyz(d65());
    float t = c.x + c.y + c.z;
    CHECK_NEAR(c.x / t, 0.3127, 0.003);
    CHECK_NEAR(c.y / t, 0.3290, 0.003);
    CHECK_NEAR(c.y, 1, 1e-4);
    V3 e = spdToXyz(Spd(1.0f));
    t = e.x + e.y + e.z;
    CHECK_NEAR(e.x / t, 1.0 / 3, 0.003);
    CHECK_NEAR(e.y / t, 1.0 / 3, 0.003);
}
TEST(spectrum, "blackbody chromaticity on the Planckian locus") {
    // Published CIE 1931 coordinates at 2856 K (illuminant A) and 6500 K.
    V3 a = spdToXyz(blackbody(2856)), b = spdToXyz(blackbody(6500));
    CHECK_NEAR(a.x / (a.x + a.y + a.z), 0.4476, 0.004);
    CHECK_NEAR(a.y / (a.x + a.y + a.z), 0.4074, 0.004);
    CHECK_NEAR(b.x / (b.x + b.y + b.z), 0.3135, 0.004);
    CHECK_NEAR(b.y / (b.x + b.y + b.z), 0.3237, 0.004);
}
TEST(spectrum, "Wien displacement") {
    Spd s = blackbody(5000);
    int best = 0;
    for (int i = 0; i < kSpdSize; ++i) if (s.t[i] > s.t[best]) best = i;
    CHECK_NEAR(360 + best * 5, 2.897771955e6 / 5000, 3);
}
TEST(spectrum, "reflectance upsampling round trips in sRGB and stays in 0..1") {
    const V3 cs[] = {{0.8f, 0.1f, 0.1f}, {0.1f, 0.5f, 0.2f}, {0.06f, 0.1f, 0.6f}, {0.9f, 0.85f, 0.3f}, {0.5f, 0.5f, 0.5f}, {0.02f, 0.3f, 0.4f}};
    for (const V3& c : cs) {
        Spd s = reflectanceFromRgb(c), w = d65();
        for (float v : s.t) CHECK(v >= 0 && v <= 1);
        for (int i = 0; i < kSpdSize; ++i) w.t[i] *= s.t[i];
        V3 r = xyzToLinearSrgb(spdToXyz(w));
        for (int k = 0; k < 3; ++k) CHECK_NEAR(r[k], c[k], 0.006);
    }
}
TEST(spectrum, "illuminant upsampling round trips") {
    V3 c(0.3f, 0.55f, 0.9f), r = xyzToLinearSrgb(spdToXyz(illuminantFromRgb(c)));
    for (int k = 0; k < 3; ++k) CHECK_NEAR(r[k], c[k], 1e-3);
}
TEST(spectrum, "wavelength sampling is unbiased for a constant spectrum") {
    V3 m;
    const int n = 1 << 14;
    for (int i = 0; i < n; ++i) m += specToXyz(Spec(1), Waves::sample((i + 0.5f) / n)) / float(n);
    V3 e = spdToXyz(Spd(1.0f));
    for (int k = 0; k < 3; ++k) CHECK_NEAR(m[k] / e[k], 1, 2e-3);
}
TEST(spectrum, "wavelength pdf integrates to one") {
    double s = 0;
    for (int i = 0; i < 4700; ++i) s += wavelengthPdf(360 + (i + 0.5f) * 0.1f) * 0.1;
    CHECK_NEAR(s, 1, 2e-3);
}
TEST(spectrum, "glass indices at the d, F and C lines") {
    // Catalogue nd and Abbe numbers.
    struct G { const char* n; double nd, vd, tn, tv; } g[] = {{"bk7", 1.51680, 64.17, 1e-4, 0.1}, {"sf10", 1.72828, 28.53, 2e-4, 0.1},
        {"sf11", 1.78472, 25.68, 2e-4, 0.15}, {"silica", 1.45846, 67.8, 1e-4, 0.2}, {"diamond", 2.4176, 55.3, 2e-3, 1.0}};
    for (auto& x : g) {
        double d = glassIndex(x.n, 587.56), F = glassIndex(x.n, 486.13), C = glassIndex(x.n, 656.27);
        CHECK_NEAR(d, x.nd, x.tn);
        CHECK_NEAR((d - 1) / (F - C), x.vd, x.tv);
    }
}

// --- sampler -------------------------------------------------------------------------------

TEST(spectrum, "Sobol second dimension matches the direction number recurrence") {
    uint32_t v[32];
    v[0] = 1u << 31;
    for (int i = 1; i < 32; ++i) v[i] = v[i - 1] ^ (v[i - 1] >> 1);  // primitive polynomial x + 1
    for (uint32_t i : {1u, 2u, 3u, 7u, 1000u, 123456u, 0xdeadbeefu}) {
        uint32_t x = 0;
        for (int b = 0; b < 32; ++b) if (i >> b & 1) x ^= v[b];
        CHECK(x == sobol1(i));
    }
}
template <class F> static bool isNet(F point, int m) {
    // Every elementary interval of area 2^-m holds exactly one of 2^m points.
    const int n = 1 << m;
    for (int a = 0; a <= m; ++a) {
        std::set<uint32_t> seen;
        for (int i = 0; i < n; ++i) {
            P2 p = point(i);
            uint32_t cx = uint32_t(p.x * (1 << a)), cy = uint32_t(p.y * (1 << (m - a)));
            if (!seen.insert((cx << 16) | cy).second) return false;
        }
    }
    return true;
}
TEST(spectrum, "Sobol and its Owen scramble are (0,m,2)-nets") {
    for (int m : {4, 6, 8}) {
        CHECK(isNet([](uint32_t i) { return P2{toUnit(sobol0(i)), toUnit(sobol1(i))}; }, m));
        for (uint32_t seed : {1u, 77u, 4242u})
            CHECK(isNet([&](uint32_t i) { return P2{toUnit(owenScramble(sobol0(i), hashMix(seed))), toUnit(owenScramble(sobol1(i), hashMix(seed + 9)))}; }, m));
        // The padded sampler keeps the property in later dimension pairs, shuffled index and all.
        for (int skip : {0, 3, 11})
            CHECK(isNet([&](uint32_t i) { Sampler s(99, i); for (int k = 0; k < skip; ++k) s.get2D(); return s.get2D(); }, m));
    }
}
TEST(spectrum, "Owen scrambled Sobol beats independent sampling on a smooth integrand") {
    auto f = [](P2 p) { return std::exp(p.x) * std::cos(p.y); };
    const double exact = (std::exp(1.0) - 1) * std::sin(1.0);
    double es = 0, er = 0;
    const int n = 256, runs = 64;
    uint32_t h = 1;
    for (int r = 0; r < runs; ++r) {
        double a = 0, b = 0;
        for (int i = 0; i < n; ++i) {
            Sampler s(uint32_t(r) * 7919u, uint32_t(i));
            a += f(s.get2D()) / n;
            h = hashMix(h + 0x9e3779b9u); float x = toUnit(h);
            h = hashMix(h + 0x9e3779b9u); float y = toUnit(h);
            b += f({x, y}) / n;
        }
        es += (a - exact) * (a - exact);
        er += (b - exact) * (b - exact);
    }
    CHECK(es * 100 < er);  // at least ten times lower RMS error
}
TEST(spectrum, "different dimensions are uncorrelated") {
    double c = 0;
    const int n = 1 << 14;
    for (int i = 0; i < n; ++i) {
        Sampler s(5, uint32_t(i));
        P2 a = s.get2D(), b = s.get2D();
        c += (a.x - 0.5) * (b.x - 0.5) / n;
    }
    CHECK_NEAR(c, 0, 0.003);
}
