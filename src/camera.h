#pragma once
#include "sampler.h"

namespace pm {

struct Camera {
    V3 eye{0, 1, 5}, look{0, 0, 0}, up{0, 1, 0};
    float fovY = 40, aperture = 0, focus = 0;  // focus 0 means distance to `look`
    int blades = 0;                            // 0 is a round iris
    float bladeRotation = 0;
    int width = 1000, height = 700;

    void finalize();
    Ray generate(float px, float py, P2 lens) const;
    // Connects point p to a sampled lens point. Returns false when outside the frame.
    bool connect(const V3& p, P2 lens, float& px, float& py, V3& lensPoint, float& importance) const;
    void sampleIris(P2 u, float& x, float& y) const;

private:
    V3 fx_, fy_, fz_;
    float halfW_ = 1, halfH_ = 1, focusDist_ = 1, pixelArea_ = 1;
};

}  // namespace pm
