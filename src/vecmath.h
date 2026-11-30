#pragma once
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>

namespace pm {

constexpr float kPi = 3.14159265358979323846f;
constexpr float kInvPi = 1.0f / kPi;
constexpr float kInf = std::numeric_limits<float>::infinity();
constexpr float kOneMinusEps = 0x1.fffffep-1f;

inline float sqr(float x) { return x * x; }
inline float clampf(float x, float a, float b) { return x < a ? a : (x > b ? b : x); }
inline float lerpf(float a, float b, float t) { return a + (b - a) * t; }
inline float safeSqrt(float x) { return x > 0 ? std::sqrt(x) : 0.0f; }
inline float radians(float d) { return d * (kPi / 180.0f); }

struct V3 {
    float x = 0, y = 0, z = 0;
    V3() = default;
    V3(float a, float b, float c) : x(a), y(b), z(c) {}
    float operator[](int i) const { return i == 0 ? x : (i == 1 ? y : z); }
    V3 operator+(const V3& o) const { return {x + o.x, y + o.y, z + o.z}; }
    V3 operator-(const V3& o) const { return {x - o.x, y - o.y, z - o.z}; }
    V3 operator-() const { return {-x, -y, -z}; }
    V3 operator*(float s) const { return {x * s, y * s, z * s}; }
    V3 operator/(float s) const { return *this * (1.0f / s); }
    V3 operator*(const V3& o) const { return {x * o.x, y * o.y, z * o.z}; }
    V3& operator+=(const V3& o) { x += o.x; y += o.y; z += o.z; return *this; }
    V3& operator*=(float s) { x *= s; y *= s; z *= s; return *this; }
};
inline V3 operator*(float s, const V3& v) { return v * s; }
inline float dot(const V3& a, const V3& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
inline float absDot(const V3& a, const V3& b) { return std::fabs(dot(a, b)); }
inline V3 cross(const V3& a, const V3& b) {
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}
inline float length2(const V3& v) { return dot(v, v); }
inline float length(const V3& v) { return std::sqrt(dot(v, v)); }
inline V3 normalize(const V3& v) {
    float l = length(v);
    return l > 0 ? v / l : V3(0, 0, 1);
}
inline V3 minv(const V3& a, const V3& b) { return {std::min(a.x, b.x), std::min(a.y, b.y), std::min(a.z, b.z)}; }
inline V3 maxv(const V3& a, const V3& b) { return {std::max(a.x, b.x), std::max(a.y, b.y), std::max(a.z, b.z)}; }
inline V3 reflect(const V3& w, const V3& n) { return n * (2 * dot(w, n)) - w; }

// Orthonormal basis (Duff et al. 2017).
struct Frame {
    V3 s, t, n;
    explicit Frame(const V3& nn) : n(nn) {
        float sign = std::copysign(1.0f, n.z);
        float a = -1.0f / (sign + n.z), b = n.x * n.y * a;
        s = V3(1 + sign * n.x * n.x * a, sign * b, -sign * n.x);
        t = V3(b, sign + n.y * n.y * a, -n.y);
    }
    V3 toLocal(const V3& v) const { return {dot(v, s), dot(v, t), dot(v, n)}; }
    V3 toWorld(const V3& v) const { return s * v.x + t * v.y + n * v.z; }
};

struct Ray {
    V3 o, d;
    float tmax = kInf;
};

struct Aabb {
    V3 lo{kInf, kInf, kInf}, hi{-kInf, -kInf, -kInf};
    void grow(const V3& p) { lo = minv(lo, p); hi = maxv(hi, p); }
    void grow(const Aabb& b) { lo = minv(lo, b.lo); hi = maxv(hi, b.hi); }
    V3 center() const { return (lo + hi) * 0.5f; }
    bool empty() const { return lo.x > hi.x; }
    float area() const {
        if (empty()) return 0;
        V3 d = hi - lo;
        return 2 * (d.x * d.y + d.y * d.z + d.z * d.x);
    }
};

inline V3 sphericalDir(float cosT, float phi) {
    float s = safeSqrt(1 - cosT * cosT);
    return {s * std::cos(phi), s * std::sin(phi), cosT};
}
// Concentric map of the unit square to the unit disk.
inline void sampleDisk(float u1, float u2, float& x, float& y) {
    float a = 2 * u1 - 1, b = 2 * u2 - 1;
    if (a == 0 && b == 0) { x = y = 0; return; }
    float r, phi;
    if (std::fabs(a) > std::fabs(b)) { r = a; phi = (kPi / 4) * (b / a); }
    else { r = b; phi = (kPi / 2) - (kPi / 4) * (a / b); }
    x = r * std::cos(phi);
    y = r * std::sin(phi);
}
inline V3 sampleCosine(float u1, float u2) {
    float x, y;
    sampleDisk(u1, u2, x, y);
    return {x, y, safeSqrt(1 - x * x - y * y)};
}
inline float powerHeuristic(float a, float b) {
    float a2 = a * a, b2 = b * b;
    if (std::isinf(a2)) return 1;
    return a2 + b2 > 0 ? a2 / (a2 + b2) : 0;
}
// Surface points are pushed off along the geometric normal, scaled to the coordinate magnitude.
inline V3 offsetPoint(const V3& p, const V3& ng, const V3& w) {
    float m = std::max({1.0f, std::fabs(p.x), std::fabs(p.y), std::fabs(p.z)});
    float e = 4e-5f * m;
    return p + ng * (dot(ng, w) > 0 ? e : -e);
}

}  // namespace pm
