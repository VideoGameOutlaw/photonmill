#pragma once
#include "vecmath.h"

namespace pm {

// Unpolarised reflectance of a dielectric interface. cosI > 0 is the outside; eta = nInside/nOutside.
float fresnelDielectric(float cosI, float eta);
// Unpolarised reflectance of a conductor with relative complex index n + ik.
float fresnelConductor(float cosI, float n, float k);
// Airy reflectance of a film (index nFilm, thickness nm) between n0 and the complex substrate.
float fresnelFilm(float cosI, float n0, float nFilm, float nBase, float kBase, float thicknessNm, float lambdaNm);
// Cosine-weighted hemispherical average of fresnelDielectric as seen from the dense side.
float internalDiffuseFresnel(float eta);
bool refract(const V3& wo, const V3& n, float eta, V3& wt, float* etaPath);

}  // namespace pm
