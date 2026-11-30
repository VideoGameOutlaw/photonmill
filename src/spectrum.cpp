#include "spectrum.h"
#include <map>

namespace pm {

float wavelengthPdf(float lambda) {
    if (lambda < kLambdaMin || lambda > kLambdaMax) return 0;
    float c = std::cosh(0.0072f * (lambda - 538.0f));
    return 0.0039398042f / (c * c);
}

Waves Waves::sample(float u) {
    Waves w;
    for (int i = 0; i < kWaves; ++i) {
        float x = u + i * (1.0f / kWaves);
        if (x >= 1) x -= 1;
        float l = 538.0f - 138.888889f * std::atanh(0.85691062f - 1.82750197f * x);
        w.lambda[i] = clampf(l, kLambdaMin, kLambdaMax);
        w.pdf[i] = wavelengthPdf(w.lambda[i]);
    }
    return w;
}

Spd Spd::table(const std::vector<std::pair<float, float>>& p) {
    return from([&](float l) {
        if (l <= p.front().first) return p.front().second;
        for (size_t i = 1; i < p.size(); ++i)
            if (l <= p[i].first)
                return lerpf(p[i - 1].second, p[i].second, (l - p[i - 1].first) / (p[i].first - p[i - 1].first));
        return p.back().second;
    });
}

static float lobe(float l, float mu, float s1, float s2) {
    float t = (l - mu) * (l < mu ? s1 : s2);
    return std::exp(-0.5f * t * t);
}
V3 cieXyz(float l) {
    return {0.362f * lobe(l, 442.0f, 0.0624f, 0.0374f) + 1.056f * lobe(l, 599.8f, 0.0264f, 0.0323f) -
                0.065f * lobe(l, 501.1f, 0.0490f, 0.0382f),
            0.821f * lobe(l, 568.8f, 0.0213f, 0.0247f) + 0.286f * lobe(l, 530.9f, 0.0613f, 0.0322f),
            1.217f * lobe(l, 437.0f, 0.0845f, 0.0278f) + 0.681f * lobe(l, 459.0f, 0.0385f, 0.0725f)};
}

V3 xyzToLinearSrgb(const V3& c) {
    return {3.2404542f * c.x - 1.5371385f * c.y - 0.4985314f * c.z,
            -0.9692660f * c.x + 1.8760108f * c.y + 0.0415560f * c.z,
            0.0556434f * c.x - 0.2040259f * c.y + 1.0572252f * c.z};
}
V3 linearSrgbToXyz(const V3& c) {
    return {0.4124564f * c.x + 0.3575761f * c.y + 0.1804375f * c.z,
            0.2126729f * c.x + 0.7151522f * c.y + 0.0721750f * c.z,
            0.0193339f * c.x + 0.1191920f * c.y + 0.9503041f * c.z};
}
V3 spdToXyz(const Spd& s) {
    V3 r;
    for (int i = 0; i < kSpdSize; ++i) {
        float w = (i == 0 || i == kSpdSize - 1) ? 0.5f : 1.0f;
        r += cieXyz(kLambdaMin + i * kLambdaStep) * (s.t[i] * w * kLambdaStep);
    }
    return r / kCieYIntegral;
}
V3 specToXyz(const Spec& s, const Waves& w) {
    V3 r;
    for (int i = 0; i < kWaves; ++i)
        if (s[i] != 0 && w.pdf[i] > 0) r += cieXyz(w.lambda[i]) * (s[i] / w.pdf[i]);
    return r / (kCieYIntegral * kWaves);
}

Spd d65() {
    static const float v[] = {46.6383f, 52.0891f, 49.9755f, 54.6482f, 82.7549f, 91.486f, 93.4318f, 86.6823f,
        104.865f, 117.008f, 117.812f, 114.861f, 115.923f, 108.811f, 109.354f, 107.802f, 104.79f, 107.689f,
        104.405f, 104.046f, 100.0f, 96.3342f, 95.788f, 88.6856f, 90.0062f, 89.5991f, 87.6987f, 83.2886f,
        83.6992f, 80.0268f, 80.2146f, 82.2778f, 78.2842f, 69.7213f, 71.6091f, 74.349f, 61.604f, 69.8856f,
        75.087f, 63.5927f, 46.4182f, 66.8054f, 63.3828f, 64.304f, 59.4519f, 51.959f, 57.4406f, 60.3125f};
    static const Spd cached = [] {
        std::vector<std::pair<float, float>> p;
        for (int i = 0; i < 48; ++i) p.push_back({360.0f + 10 * i, v[i]});
        Spd s = Spd::table(p);
        return s.scaled(1 / spdToXyz(s).y);
    }();
    return cached;
}
Spd blackbody(float kelvin) {
    Spd s = Spd::from([&](float l) {
        double m = l * 1e-9, c2 = 1.438776877e-2;
        return float(std::pow(560e-9 / m, 5) * (std::exp(c2 / (560e-9 * kelvin)) - 1) / (std::exp(c2 / (m * kelvin)) - 1));
    });
    return s.scaled(1 / spdToXyz(s).y);
}

// Jakob and Hanika 2019: reflectance is a sigmoid of a quadratic in wavelength. The three
// coefficients are found here by damped Gauss-Newton on the linear sRGB residual under D65.
static float sigmoid(float x) { return 0.5f + x / (2 * std::sqrt(1 + x * x)); }
Spd reflectanceFromRgb(const V3& rgbIn) {
    V3 rgb(clampf(rgbIn.x, 0, 1), clampf(rgbIn.y, 0, 1), clampf(rgbIn.z, 0, 1));
    if (rgb.x == rgb.y && rgb.y == rgb.z) return Spd(rgb.x);
    const float lo = 0.004f, hi = 0.985f;
    rgb = V3(clampf(rgb.x, lo, hi), clampf(rgb.y, lo, hi), clampf(rgb.z, lo, hi));
    static const Spd white = d65();
    auto make = [](const double c[3]) {
        return Spd::from([&](float l) {
            double x = (l - 360.0) / 470.0;
            return sigmoid(float(c[0] * x * x + c[1] * x + c[2]));
        });
    };
    auto rgbOf = [&](const double c[3]) {
        Spd s = make(c);
        for (int i = 0; i < kSpdSize; ++i) s.t[i] *= white.t[i];
        return xyzToLinearSrgb(spdToXyz(s));
    };
    auto err = [&](const V3& a) { return length2(a - rgb); };
    double c[3] = {0, 0, 0}, mu = 1e-6;
    V3 cur = rgbOf(c);
    float e = err(cur);
    for (int it = 0; it < 200 && e > 1e-10f; ++it) {
        double J[3][3];
        for (int j = 0; j < 3; ++j) {
            double h = 1e-2 * std::max(1.0, std::fabs(c[j]) * 0.05), d[3] = {c[0], c[1], c[2]}, b[3] = {c[0], c[1], c[2]};
            d[j] += h; b[j] -= h;
            V3 a = rgbOf(d), z = rgbOf(b);
            for (int i = 0; i < 3; ++i) J[i][j] = (a[i] - z[i]) / (2 * h);
        }
        double A[3][4];
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) {
                A[i][j] = 0;
                for (int k = 0; k < 3; ++k) A[i][j] += J[k][i] * J[k][j];
            }
            A[i][i] *= 1 + mu;
            A[i][i] += 1e-12;
            A[i][3] = 0;
            for (int k = 0; k < 3; ++k) A[i][3] += J[k][i] * (rgb[k] - cur[k]);
        }
        for (int i = 0; i < 3; ++i) {
            int p = i;
            for (int r = i + 1; r < 3; ++r) if (std::fabs(A[r][i]) > std::fabs(A[p][i])) p = r;
            for (int k = 0; k < 4; ++k) std::swap(A[i][k], A[p][k]);
            for (int r = 0; r < 3; ++r) {
                if (r == i || A[i][i] == 0) continue;
                double f = A[r][i] / A[i][i];
                for (int k = i; k < 4; ++k) A[r][k] -= f * A[i][k];
            }
        }
        double n[3];
        for (int i = 0; i < 3; ++i) n[i] = c[i] + (A[i][i] != 0 ? A[i][3] / A[i][i] : 0);
        for (double& x : n) x = std::max(-400.0, std::min(400.0, x));
        V3 nr = rgbOf(n);
        float ne = err(nr);
        if (ne < e) { std::copy(n, n + 3, c); cur = nr; e = ne; mu = std::max(mu * 0.3, 1e-9); }
        else { mu = std::max(mu * 8, 1e-5); if (mu > 1e8) break; }
    }
    return make(c);
}

const IlluminantBasis& IlluminantBasis::get() {
    static const IlluminantBasis b = [] {
        IlluminantBasis r;
        Spd w = d65();
        auto step = [](float l, float c, float s) { return 1 / (1 + std::exp(-(l - c) / s)); };
        double m[3][6] = {};
        for (int i = 0; i < kSpdSize; ++i) {
            float l = kLambdaMin + i * kLambdaStep;
            float red = step(l, 586, 9), blue = 1 - step(l, 492, 9);
            r.basis[0].t[i] = red * w.t[i];
            r.basis[1].t[i] = (1 - red - blue) * w.t[i];
            r.basis[2].t[i] = blue * w.t[i];
        }
        for (int j = 0; j < 3; ++j) {
            V3 c = xyzToLinearSrgb(spdToXyz(r.basis[j]));
            for (int i = 0; i < 3; ++i) m[i][j] = c[i];
            m[j][3 + j] = 1;
        }
        for (int i = 0; i < 3; ++i) {
            double d = m[i][i];
            for (double& x : m[i]) x /= d;
            for (int q = 0; q < 3; ++q) {
                if (q == i) continue;
                double f = m[q][i];
                for (int k = 0; k < 6; ++k) m[q][k] -= f * m[i][k];
            }
        }
        for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) r.inv[i][j] = float(m[i][3 + j]);
        return r;
    }();
    return b;
}
V3 IlluminantBasis::coefficients(const V3& c) const {
    V3 r(inv[0][0] * c.x + inv[0][1] * c.y + inv[0][2] * c.z, inv[1][0] * c.x + inv[1][1] * c.y + inv[1][2] * c.z,
         inv[2][0] * c.x + inv[2][1] * c.y + inv[2][2] * c.z);
    return maxv(r, V3(0, 0, 0));
}
Spd illuminantFromRgb(const V3& rgb) {
    const auto& b = IlluminantBasis::get();
    V3 c = b.coefficients(rgb);
    Spd r;
    for (int i = 0; i < kSpdSize; ++i)
        r.t[i] = c.x * b.basis[0].t[i] + c.y * b.basis[1].t[i] + c.z * b.basis[2].t[i];
    return r;
}

// Sellmeier coefficients (B, C in micrometres squared) from the manufacturers' published sheets.
struct Sellmeier { double b[3], c[3]; };
static const std::map<std::string, Sellmeier>& glasses() {
    static const std::map<std::string, Sellmeier> g = {
        {"bk7", {{1.03961212, 0.231792344, 1.01046945}, {0.00600069867, 0.0200179144, 103.560653}}},
        {"sf10", {{1.62153902, 0.256287842, 1.64447552}, {0.0122241457, 0.0595736775, 147.468793}}},
        {"sf11", {{1.73759695, 0.313747346, 1.89878101}, {0.013188707, 0.0623068142, 155.23629}}},
        {"silica", {{0.6961663, 0.4079426, 0.8974794}, {0.0046791482586, 0.0135120630730, 97.9340025}}},
        {"diamond", {{4.3356, 0.3306, 0.0}, {0.011236, 0.030625, 1.0}}},
        {"sapphire", {{1.4313493, 0.65054713, 5.3414021}, {0.0052799261, 0.0142382647, 325.017834}}},
        {"water", {{0.5684027565, 0.1726177391, 0.02086189578}, {0.005101829712, 0.01821153936, 0.02620722293}}},
    };
    return g;
}
double glassIndex(const std::string& name, double nm) {
    auto it = glasses().find(name);
    if (it == glasses().end()) return 0;
    double l2 = nm * nm * 1e-6, s = 1;
    for (int i = 0; i < 3; ++i) s += it->second.b[i] * l2 / (l2 - it->second.c[i]);
    return std::sqrt(s);
}
bool glassIor(const std::string& name, Spd& out) {
    if (!glasses().count(name)) return false;
    out = Spd::from([&](float l) { return float(glassIndex(name, l)); });
    return true;
}
std::vector<std::string> glassNames() {
    std::vector<std::string> r;
    for (auto& g : glasses()) r.push_back(g.first);
    return r;
}

// Complex indices, coarse samples of the published measurements: Johnson and Christy 1972 for the
// noble metals, Rakic 1995 for aluminium.
struct Metal { std::vector<float> l, n, k; };
static const std::map<std::string, Metal>& metals() {
    static const std::map<std::string, Metal> m = {
        {"gold", {{354, 368, 381, 397, 413, 431, 451, 471, 496, 521, 549, 582, 617, 660, 705, 756, 821},
                  {1.50f, 1.48f, 1.46f, 1.47f, 1.46f, 1.45f, 1.38f, 1.31f, 1.04f, 0.62f, 0.43f, 0.29f, 0.21f, 0.14f, 0.13f, 0.14f, 0.16f},
                  {1.878f, 1.895f, 1.933f, 1.952f, 1.958f, 1.948f, 1.914f, 1.849f, 1.833f, 2.081f, 2.455f, 2.863f, 3.272f, 3.697f, 4.103f, 4.542f, 5.083f}}},
        {"copper", {{354, 381, 413, 451, 496, 521, 549, 582, 617, 660, 705, 756, 821},
                    {1.28f, 1.19f, 1.18f, 1.15f, 1.13f, 1.12f, 1.02f, 0.70f, 0.30f, 0.22f, 0.21f, 0.24f, 0.26f},
                    {2.05f, 2.14f, 2.21f, 2.40f, 2.56f, 2.60f, 2.58f, 2.70f, 3.205f, 3.747f, 4.205f, 4.665f, 5.18f}}},
        {"aluminium", {{360, 400, 450, 500, 550, 600, 650, 700, 750, 800, 830},
                       {0.40f, 0.49f, 0.618f, 0.769f, 0.958f, 1.20f, 1.47f, 1.83f, 2.40f, 2.80f, 2.75f},
                       {4.35f, 4.86f, 5.47f, 6.08f, 6.69f, 7.26f, 7.79f, 8.31f, 8.62f, 8.45f, 8.31f}}},
        {"silver", {{354, 397, 451, 496, 549, 617, 705, 821},
                    {0.10f, 0.05f, 0.04f, 0.05f, 0.06f, 0.06f, 0.04f, 0.04f},
                    {1.42f, 2.07f, 2.657f, 3.093f, 3.586f, 4.152f, 4.838f, 5.727f}}},
    };
    return m;
}
bool metalIor(const std::string& name, Spd& n, Spd& k) {
    auto it = metals().find(name);
    if (it == metals().end()) return false;
    std::vector<std::pair<float, float>> a, b;
    for (size_t i = 0; i < it->second.l.size(); ++i) {
        a.push_back({it->second.l[i], it->second.n[i]});
        b.push_back({it->second.l[i], it->second.k[i]});
    }
    n = Spd::table(a);
    k = Spd::table(b);
    return true;
}
std::vector<std::string> metalNames() {
    std::vector<std::string> r;
    for (auto& g : metals()) r.push_back(g.first);
    return r;
}

}  // namespace pm
