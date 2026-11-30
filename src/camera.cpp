#include "camera.h"

namespace pm {

void Camera::finalize() {
    fz_ = normalize(look - eye);
    fx_ = normalize(cross(fz_, up));
    fy_ = cross(fx_, fz_);
    halfH_ = std::tan(radians(fovY) * 0.5f);
    halfW_ = halfH_ * width / height;
    focusDist_ = focus > 0 ? focus : length(look - eye);
    pixelArea_ = 4 * halfW_ * halfH_ / (float(width) * float(height));
}

// Uniform point in a regular polygon (or disk) of circumradius `aperture`.
void Camera::sampleIris(P2 u, float& x, float& y) const {
    if (blades < 3) {
        sampleDisk(u.x, u.y, x, y);
    } else {
        float s = u.x * blades;
        int k = std::min(int(s), blades - 1);
        float a = s - k;
        float r = std::sqrt(a), b = u.y;  // uniform in the triangle (center, v0, v1)
        float a0 = radians(bladeRotation) + 2 * kPi * k / blades, a1 = a0 + 2 * kPi / blades;
        x = r * ((1 - b) * std::cos(a0) + b * std::cos(a1));
        y = r * ((1 - b) * std::sin(a0) + b * std::sin(a1));
    }
    x *= aperture;
    y *= aperture;
}

Ray Camera::generate(float px, float py, P2 lens) const {
    float sx = (2 * px / width - 1) * halfW_, sy = (1 - 2 * py / height) * halfH_;
    V3 f = eye + (fx_ * sx + fy_ * sy + fz_) * focusDist_;
    V3 o = eye;
    if (aperture > 0) {
        float x, y;
        sampleIris(lens, x, y);
        o += fx_ * x + fy_ * y;
    }
    return {o, normalize(f - o), kInf};
}

bool Camera::connect(const V3& p, P2 lens, float& px, float& py, V3& lp, float& imp) const {
    lp = eye;
    if (aperture > 0) {
        float x, y;
        sampleIris(lens, x, y);
        lp += fx_ * x + fy_ * y;
    }
    V3 d = p - lp;
    float depth = dot(d, fz_);
    if (depth <= 1e-4f) return false;
    V3 q = lp + d * (focusDist_ / depth) - eye;
    float sx = dot(q, fx_) / focusDist_, sy = dot(q, fy_) / focusDist_;
    px = (sx / halfW_ + 1) * 0.5f * width;
    py = (1 - sy / halfH_) * 0.5f * height;
    if (!(px >= 0 && px < width && py >= 0 && py < height)) return false;
    float c = depth / length(d);
    imp = 1 / (pixelArea_ * c * c * c);
    return true;
}

}  // namespace pm
