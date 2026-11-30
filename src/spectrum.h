#pragma once
#include <array>
#include <string>
#include <vector>
#include "vecmath.h"

namespace pm {

constexpr int kWaves = 4;
constexpr float kLambdaMin = 360.0f, kLambdaMax = 830.0f, kLambdaStep = 5.0f;
constexpr int kSpdSize = 95;

// Values at the four wavelengths carried by one path.
struct Spec {
    float v[kWaves] = {0, 0, 0, 0};
    Spec() = default;
    explicit Spec(float c) { for (float& x : v) x = c; }
    float operator[](int i) const { return v[i]; }
    float& operator[](int i) { return v[i]; }
#define PM_OP(op)                                                                       \
    Spec operator op(const Spec& o) const { Spec r; for (int i = 0; i < kWaves; ++i) r.v[i] = v[i] op o.v[i]; return r; } \
    Spec operator op(float s) const { Spec r; for (int i = 0; i < kWaves; ++i) r.v[i] = v[i] op s; return r; }
    PM_OP(+) PM_OP(-) PM_OP(*) PM_OP(/)
#undef PM_OP
    Spec& operator+=(const Spec& o) { for (int i = 0; i < kWaves; ++i) v[i] += o.v[i]; return *this; }
    Spec& operator*=(const Spec& o) { for (int i = 0; i < kWaves; ++i) v[i] *= o.v[i]; return *this; }
    Spec& operator*=(float s) { for (float& x : v) x *= s; return *this; }
    float maxValue() const { return std::max(std::max(v[0], v[1]), std::max(v[2], v[3])); }
    float average() const { return 0.25f * (v[0] + v[1] + v[2] + v[3]); }
    bool finite() const { return std::isfinite(v[0]) && std::isfinite(v[1]) && std::isfinite(v[2]) && std::isfinite(v[3]); }
    bool black() const { return v[0] == 0 && v[1] == 0 && v[2] == 0 && v[3] == 0; }
};
inline Spec operator*(float s, const Spec& a) { return a * s; }
inline Spec expNeg(const Spec& s) {
    Spec r;
    for (int i = 0; i < kWaves; ++i) r[i] = std::exp(-s[i]);
    return r;
}

struct Waves {
    float lambda[kWaves];
    float pdf[kWaves];
    // Samples the hero wavelength in proportion to visual importance; the other three are
    // rotations by a quarter of the unit interval.
    static Waves sample(float u);
};
float wavelengthPdf(float lambda);

// Spectral distribution tabulated every 5 nm over 360..830 nm, linearly interpolated.
struct Spd {
    std::array<float, kSpdSize> t{};
    Spd() = default;
    explicit Spd(float c) { t.fill(c); }
    float at(float lambda) const {
        float x = clampf((lambda - kLambdaMin) / kLambdaStep, 0.0f, float(kSpdSize - 1));
        int i = std::min(int(x), kSpdSize - 2);
        return lerpf(t[i], t[i + 1], x - i);
    }
    Spec eval(const Waves& w) const {
        Spec r;
        for (int i = 0; i < kWaves; ++i) r[i] = at(w.lambda[i]);
        return r;
    }
    Spd scaled(float s) const { Spd r = *this; for (float& x : r.t) x *= s; return r; }
    float maxValue() const { float m = 0; for (float x : t) m = std::max(m, x); return m; }
    bool constant() const { for (float x : t) if (x != t[0]) return false; return true; }
    template <class F> static Spd from(F f) {
        Spd r;
        for (int i = 0; i < kSpdSize; ++i) r.t[i] = f(kLambdaMin + i * kLambdaStep);
        return r;
    }
    static Spd table(const std::vector<std::pair<float, float>>& pts);
};

// CIE 1931 2-degree colour matching functions (Wyman, Sloan and Shirley 2013 multi-lobe fit).
V3 cieXyz(float lambda);
constexpr float kCieYIntegral = 106.856895f;

V3 xyzToLinearSrgb(const V3& xyz);
V3 linearSrgbToXyz(const V3& rgb);
V3 spdToXyz(const Spd& s);                // radiance -> XYZ
V3 specToXyz(const Spec& s, const Waves& w);  // Monte Carlo estimate carried by one path

Spd d65();                    // scaled so that luminance Y = 1
Spd blackbody(float kelvin);  // scaled so that luminance Y = 1
Spd reflectanceFromRgb(const V3& linearRgb);  // smooth, bounded to [0,1]
Spd illuminantFromRgb(const V3& linearRgb);   // unbounded, linear in rgb
// The three basis spectra (already times D65) and matrix behind illuminantFromRgb.
struct IlluminantBasis {
    Spd basis[3];
    V3 coefficients(const V3& rgb) const;
    float inv[3][3];
    static const IlluminantBasis& get();
};

bool glassIor(const std::string& name, Spd& out);
bool metalIor(const std::string& name, Spd& n, Spd& k);
double glassIndex(const std::string& name, double lambdaNm);
std::vector<std::string> glassNames();
std::vector<std::string> metalNames();

}  // namespace pm
