#pragma once
#include <vector>
#include "geometry.h"
#include "sampler.h"
#include "spectrum.h"

namespace pm {

struct Light {
    Shape shape = Shape::Quad;
    int prim = -1;
    Spd radiance;
    float cosCone = -2;  // quads only: emission restricted to a cone about the normal when >= -1
    float power = 0;     // relative luminous power
    bool beam() const { return cosCone >= -1; }
};

struct LightSample {
    V3 wi;
    float dist = kInf;
    float pdf = 0;  // solid angle
    Spec L;
};
struct Emission {
    V3 p, n, d;
    float pdfPos = 0, pdfDir = 0;
    Spec L;
};

// Analytic sky: vertical gradient, ground, optional soft sun disk. The sampling table is an
// equirectangular luminance map; evaluation stays analytic.
class Environment {
public:
    bool present = false;
    V3 zenith, horizon, ground, sunColor;
    V3 sunDir{0, 1, 0};
    float sunCos = 2, scale = 1;
    void build();
    V3 rgb(const V3& d) const;
    Spec eval(const V3& d, const Waves& w) const;
    V3 sample(P2 u, float& pdf) const;
    float pdf(const V3& d) const;

private:
    static constexpr int W = 256, H = 128;
    std::vector<float> cdfRow_, cdfCol_, f_;
    double total_ = 0;
    float texelPdf(int x, int y) const;
};

Spec emitted(const Light& l, const V3& n, const V3& w, const Waves& waves);
bool sampleLight(const Light& l, const Geometry& g, const V3& p, P2 u, const Waves& w, LightSample& s);
float lightPdf(const Light& l, const Geometry& g, const V3& p, const V3& hitPoint, const V3& n, const V3& wi, float dist);
// Emission toward a target ball (the bounds of every caustic caster); full hemisphere if it encloses the origin.
bool sampleEmission(const Light& l, const Geometry& g, P2 up, P2 ud, const V3& targetC, float targetR, const Waves& w, Emission& e);

inline float conePdf(float cosMax) { return 1 / (2 * kPi * (1 - cosMax)); }
// 1 - cos for small cones keeps precision through the half-angle form.
V3 sampleCone(P2 u, float oneMinusCos, const V3& axis);

}  // namespace pm
