#pragma once
#include <string>
#include "sampler.h"
#include "spectrum.h"

namespace pm {

enum class MatType { Diffuse, Conductor, Dielectric, Bubble, Coated };

struct Material {
    std::string name;
    MatType type = MatType::Diffuse;
    Spd albedo{0.5f};
    Spd ior{1.5f}, k{0.0f};
    Spd filmIor{1.33f};
    float filmNm = 0;
    float alpha = 0;         // GGX width (roughness squared); below kDeltaAlpha means perfectly smooth
    bool dispersive = false; // ior varies with wavelength
    int medium = -1;         // medium inside the closed surface
    float fdrInt = 0;        // coated: internal diffuse Fresnel
    void finalize();
    bool isDelta() const;
};
constexpr float kDeltaAlpha = 1e-3f;

struct BsdfSample {
    V3 wi;
    Spec f;            // BSDF value times |cos|, divided by pdf
    float pdf = 0;     // solid angle density; 0 is never returned, delta lobes report 1
    bool delta = false;
    bool passThrough = false;  // thin film crossed without deviation
    bool transmit = false;
    bool dispersed = false;  // direction depends on wavelength: only the hero may continue
};

// A material evaluated at the path's wavelengths. Directions are local, z = shading normal.
// importance = true gives the adjoint (no radiance compression on refraction).
class Bsdf {
public:
    Bsdf(const Material& m, const Waves& w, bool importance = false);
    bool delta() const { return delta_; }
    // Rough dispersive dielectrics need a single wavelength before they can be evaluated.
    bool needsSingleWavelength() const { return m_.type == MatType::Dielectric && m_.dispersive && !delta_; }
    Spec bubbleTransmittance(float cosI) const { return Spec(1) - fresnel(std::fabs(cosI)); }
    Spec f(const V3& wo, const V3& wi) const;   // without cosine
    float pdf(const V3& wo, const V3& wi) const;
    bool sample(const V3& wo, float uc, P2 u, BsdfSample& s) const;

private:
    const Material& m_;
    const Waves& w_;
    bool importance_, delta_;
    Spec albedo_, n_, k_, filmN_;
    Spec fresnel(float cosI) const;
    float heroFresnel(float cosI) const;
    Spec roughConductor(const V3& wo, const V3& wi) const;
    float conductorSpecWeight(const V3& wo) const;
    float coatSpecWeight(const V3& wo) const;
};

// GGX helpers, exposed for tests.
float ggxD(const V3& m, float a);
float ggxLambda(const V3& w, float a);
float ggxG1(const V3& w, float a);
float ggxG2(const V3& a, const V3& b, float alpha);
V3 ggxSampleVisible(const V3& wo, float a, float u1, float u2);
float ggxVisiblePdf(const V3& wo, const V3& m, float a);
// Directional and average albedo of a lossless single-scattering GGX lobe.
float ggxAlbedo(float mu, float alpha);
float ggxAverageAlbedo(float alpha);

}  // namespace pm
