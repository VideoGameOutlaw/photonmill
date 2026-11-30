#include "fresnel.h"
#include <complex>

namespace pm {

float fresnelDielectric(float cosI, float eta) {
    cosI = clampf(cosI, -1, 1);
    if (cosI < 0) { eta = 1 / eta; cosI = -cosI; }
    float sin2T = (1 - cosI * cosI) / (eta * eta);
    if (sin2T >= 1) return 1;
    float cosT = std::sqrt(1 - sin2T);
    float p = (eta * cosI - cosT) / (eta * cosI + cosT);
    float s = (cosI - eta * cosT) / (cosI + eta * cosT);
    return 0.5f * (p * p + s * s);
}

using C = std::complex<double>;

float fresnelConductor(float cosI, float n, float k) {
    double c = clampf(std::fabs(cosI), 0, 1), s2 = 1 - c * c;
    C eta(n, k);
    C ct = std::sqrt(C(1) - C(s2) / (eta * eta));
    C p = (eta * c - ct) / (eta * c + ct), s = (C(c) - eta * ct) / (C(c) + eta * ct);
    return float(0.5 * (std::norm(p) + std::norm(s)));
}

float fresnelFilm(float cosI, float n0, float nFilm, float nBase, float kBase, float thick, float lambda) {
    double c0 = clampf(std::fabs(cosI), 1e-5f, 1), s0 = std::sqrt(std::max(0.0, 1 - c0 * c0)) * n0;
    C n1(nFilm), n2(nBase, kBase);
    C c1 = std::sqrt(C(1) - C(s0 * s0) / (n1 * n1)), c2 = std::sqrt(C(1) - C(s0 * s0) / (n2 * n2));
    if (c1.imag() < 0) c1 = -c1;
    if (c2.imag() < 0) c2 = -c2;
    C phase = std::exp(C(0, 4 * 3.14159265358979 * thick / lambda) * n1 * c1);
    double sum = 0;
    for (int pol = 0; pol < 2; ++pol) {
        C r01, r12;
        if (pol == 0) {
            r01 = (n0 * c0 - n1 * c1) / (n0 * c0 + n1 * c1);
            r12 = (n1 * c1 - n2 * c2) / (n1 * c1 + n2 * c2);
        } else {
            r01 = (n1 * c0 - C(n0) * c1) / (n1 * c0 + C(n0) * c1);
            r12 = (n2 * c1 - n1 * c2) / (n2 * c1 + n1 * c2);
        }
        sum += std::norm((r01 + r12 * phase) / (C(1) + r01 * r12 * phase));
    }
    return clampf(float(0.5 * sum), 0, 1);
}

float internalDiffuseFresnel(float eta) {
    const int n = 2048;
    double s = 0;
    for (int i = 0; i < n; ++i) {
        float mu = (i + 0.5f) / n;
        s += 2.0 * mu * fresnelDielectric(mu, 1 / eta) / n;
    }
    return float(s);
}

bool refract(const V3& wo, const V3& n, float eta, V3& wt, float* etaPath) {
    float c = dot(wo, n);
    V3 m = n;
    if (c < 0) { eta = 1 / eta; c = -c; m = -n; }
    float s2t = std::max(0.0f, 1 - c * c) / (eta * eta);
    if (s2t >= 1) return false;
    float ct = safeSqrt(1 - s2t);
    wt = -wo / eta + m * (c / eta - ct);
    if (etaPath) *etaPath = eta;
    return true;
}

}  // namespace pm
