#pragma once
#include "sampler.h"
#include "scene.h"

namespace pm {

enum class Strategy { Mis, LightOnly, BsdfOnly };

struct PathOptions {
    int maxDepth = 12;
    float clamp = 0;          // 0 disables; otherwise bounds one indirect contribution (biased)
    bool lightTracing = false;  // caustic paths are left to the light tracer
    Strategy strategy = Strategy::Mis;
};
struct Features {
    V3 normal;
    int material = -1;
    V3 position;
    bool set = false;
};

Spec tracePath(const Scene& sc, Ray ray, const Waves& w, Sampler& s, const PathOptions& opt, Features* feat);

// Shared by both tracers.
Spec mediumTransmittance(const Medium& m, const Waves& w, float t);
// Returns true for a scattering event before t (t is shortened); weight multiplies the throughput.
bool sampleMedium(const Medium& m, const Waves& w, const Spec& beta, float& t, float u, float uc, Spec& weight);
float phaseHg(float cosT, float g);
V3 samplePhaseHg(const V3& dir, float g, P2 u);

// Transmittance of a segment: zero when blocked, the film transmittance through thin bubbles.
Spec visibility(const Scene& sc, const V3& o, const V3& d, float dist, const Waves& w);

using Splat = void (*)(void* ctx, float px, float py, const V3& xyz);
void traceLightPath(const Scene& sc, const Waves& w, Sampler& s, int maxDepth, double norm, Splat splat, void* ctx);

}  // namespace pm
