#include "geometry.h"

namespace pm {

Lens Lens::make(const V3& center, const V3& axisIn, float r0, float r1, float h) {
    V3 a = normalize(axisIn);
    // Both surfaces pass through the rim circle of radius h in the plane through center.
    Lens l;
    l.r0 = r0;
    l.r1 = r1;
    l.c0 = center - a * safeSqrt(r0 * r0 - h * h);
    l.c1 = center + a * safeSqrt(r1 * r1 - h * h);
    float s0 = r0 - safeSqrt(r0 * r0 - h * h), s1 = r1 - safeSqrt(r1 * r1 - h * h);
    float ext = std::max({h, s0, s1});
    l.box.grow(center - V3(ext, ext, ext));
    l.box.grow(center + V3(ext, ext, ext));
    return l;
}

void Geometry::addTriangle(const V3& a, const V3& b, const V3& c, int mat) {
    Triangle t;
    t.p = a; t.e1 = b - a; t.e2 = c - a;
    prims.push_back({Shape::Triangle, uint32_t(triangles.size()), mat, -1});
    triangles.push_back(t);
}
void Geometry::addTriangle(const V3& a, const V3& b, const V3& c, const V3& na, const V3& nb, const V3& nc, int mat) {
    addTriangle(a, b, c, mat);
    auto& t = triangles.back();
    t.n0 = na; t.n1 = nb; t.n2 = nc;
    t.smooth = true;
}
int Geometry::addSphere(const V3& c, float r, int mat) {
    prims.push_back({Shape::Sphere, uint32_t(spheres.size()), mat, -1});
    spheres.push_back({c, r});
    return int(prims.size()) - 1;
}
int Geometry::addQuad(const V3& p, const V3& u, const V3& v, int mat) {
    V3 n = cross(u, v);
    prims.push_back({Shape::Quad, uint32_t(quads.size()), mat, -1});
    quads.push_back({p, u, v, normalize(n), length(n)});
    return int(prims.size()) - 1;
}
void Geometry::addLens(const Lens& l, int mat) {
    prims.push_back({Shape::Lens, uint32_t(lenses.size()), mat, -1});
    lenses.push_back(l);
}
void Geometry::addTorus(const Torus& t, int mat) {
    prims.push_back({Shape::Torus, uint32_t(tori.size()), mat, -1});
    tori.push_back(t);
}

Aabb Geometry::primBounds(const Prim& p) const {
    Aabb b;
    switch (p.shape) {
        case Shape::Triangle: {
            const auto& t = triangles[p.index];
            b.grow(t.p); b.grow(t.p + t.e1); b.grow(t.p + t.e2);
            break;
        }
        case Shape::Sphere: {
            const auto& s = spheres[p.index];
            b.grow(s.c - V3(s.r, s.r, s.r)); b.grow(s.c + V3(s.r, s.r, s.r));
            break;
        }
        case Shape::Quad: {
            const auto& q = quads[p.index];
            b.grow(q.p); b.grow(q.p + q.u); b.grow(q.p + q.v); b.grow(q.p + q.u + q.v);
            break;
        }
        case Shape::Lens: b = lenses[p.index].box; break;
        case Shape::Torus: {
            const auto& t = tori[p.index];
            V3 a = t.axis;
            V3 e(t.R * safeSqrt(1 - a.x * a.x) + t.r, t.R * safeSqrt(1 - a.y * a.y) + t.r, t.R * safeSqrt(1 - a.z * a.z) + t.r);
            b.grow(t.c - e); b.grow(t.c + e);
            break;
        }
    }
    V3 pad(1e-5f, 1e-5f, 1e-5f);
    b.lo = b.lo - pad * (1 + length(b.lo));
    b.hi = b.hi + pad * (1 + length(b.hi));
    return b;
}

void Geometry::build() {
    std::vector<Aabb> boxes;
    boxes.reserve(prims.size());
    for (const auto& p : prims) boxes.push_back(primBounds(p));
    bvh_.build(boxes);
}

static bool sphereRoots(const V3& o, const V3& d, const V3& c, float r, float& t0, float& t1) {
    // Stable form: discriminant from the perpendicular offset (Hearn and Baker).
    V3 f = o - c;
    float b = -dot(f, d);
    float a = dot(d, d);
    V3 q = f + d * (b / a);
    float disc = r * r - dot(q, q);
    if (disc < 0) return false;
    float s = std::sqrt(disc * a);
    float k = b + std::copysign(s, b);
    float cc = dot(f, f) - r * r;
    t0 = k != 0 ? cc / k : 0;
    t1 = k / a;
    if (t0 > t1) std::swap(t0, t1);
    return true;
}

static float torusSdf(const Torus& t, const V3& p) {
    V3 q = p - t.c;
    float h = dot(q, t.axis);
    float rad = length(q - t.axis * h) - t.R;
    return std::sqrt(rad * rad + h * h) - t.r;
}

bool Geometry::hitPrim(uint32_t id, Ray& ray, Hit& hit) const {
    const Prim& p = prims[id];
    const float tmin = 0.0f;
    switch (p.shape) {
        case Shape::Triangle: {
            const Triangle& t = triangles[p.index];
            V3 pv = cross(ray.d, t.e2);
            float det = dot(t.e1, pv);
            if (det == 0) return false;
            float inv = 1 / det;
            V3 tv = ray.o - t.p;
            float u = dot(tv, pv) * inv;
            if (!(u >= 0 && u <= 1)) return false;
            V3 qv = cross(tv, t.e1);
            float v = dot(ray.d, qv) * inv;
            if (!(v >= 0 && u + v <= 1)) return false;
            float tt = dot(t.e2, qv) * inv;
            if (!(tt > tmin && tt < ray.tmax)) return false;
            ray.tmax = hit.t = tt;
            hit.prim = id; hit.u = u; hit.v = v;
            return true;
        }
        case Shape::Sphere: {
            const Sphere& s = spheres[p.index];
            float t0, t1;
            if (!sphereRoots(ray.o, ray.d, s.c, s.r, t0, t1)) return false;
            float tt = t0 > tmin ? t0 : t1;
            if (!(tt > tmin && tt < ray.tmax)) return false;
            ray.tmax = hit.t = tt;
            hit.prim = id;
            return true;
        }
        case Shape::Quad: {
            const Quad& q = quads[p.index];
            float dn = dot(ray.d, q.n);
            if (dn == 0) return false;
            float tt = dot(q.p - ray.o, q.n) / dn;
            if (!(tt > tmin && tt < ray.tmax)) return false;
            V3 w = ray.o + ray.d * tt - q.p;
            // Solve in the (possibly skewed) parallelogram basis.
            V3 c1 = cross(w, q.v), c2 = cross(q.u, w);
            float u = dot(c1, q.n) / q.area, v = dot(c2, q.n) / q.area;
            if (u < 0 || u > 1 || v < 0 || v > 1) return false;
            ray.tmax = hit.t = tt;
            hit.prim = id; hit.u = u; hit.v = v;
            return true;
        }
        case Shape::Lens: {
            const Lens& l = lenses[p.index];
            float a0, a1, b0, b1;
            if (!sphereRoots(ray.o, ray.d, l.c0, l.r0, a0, a1) || !sphereRoots(ray.o, ray.d, l.c1, l.r1, b0, b1)) return false;
            float in = std::max(a0, b0), out = std::min(a1, b1);
            if (in >= out) return false;
            float tt = in > tmin ? in : out;
            if (!(tt > tmin && tt < ray.tmax)) return false;
            hit.second = in > tmin ? (b0 > a0) : (b1 < a1);
            ray.tmax = hit.t = tt;
            hit.prim = id;
            return true;
        }
        case Shape::Torus: {
            const Torus& t = tori[p.index];
            float b0, b1;
            if (!sphereRoots(ray.o, ray.d, t.c, t.R + t.r * 1.001f, b0, b1) || b1 <= 0) return false;
            float tt = std::max(0.0f, b0), end = std::min(b1, ray.tmax);
            float eps = 2e-5f * (t.R + t.r);
            float side = torusSdf(t, ray.o + ray.d * tt) < 0 ? -1.0f : 1.0f;
            for (int i = 0; i < 160 && tt < end; ++i) {
                float d = side * torusSdf(t, ray.o + ray.d * tt);
                if (d < eps) {
                    if (tt <= tmin) return false;
                    ray.tmax = hit.t = tt;
                    hit.prim = id;
                    return true;
                }
                tt += d;
            }
            return false;
        }
    }
    return false;
}

bool Geometry::intersect(Ray& ray, Hit& hit) const {
    bool any = false;
    const auto& ord = bvh_.order();
    bvh_.traverse(ray, [&](uint32_t i, Ray& r) {
        any |= hitPrim(ord[i], r, hit);
        return false;
    });
    return any;
}
bool Geometry::intersectBrute(Ray& ray, Hit& hit) const {
    bool any = false;
    for (uint32_t i = 0; i < prims.size(); ++i) any |= hitPrim(i, ray, hit);
    return any;
}
bool Geometry::occluded(const V3& o, const V3& d, float tmax) const {
    Ray r{o, d, tmax};
    Hit h;
    const auto& ord = bvh_.order();
    return bvh_.traverse(r, [&](uint32_t i, Ray& rr) { return hitPrim(ord[i], rr, h); });
}

Surface Geometry::surface(const Ray& ray, const Hit& hit) const {
    const Prim& p = prims[hit.prim];
    Surface s;
    s.p = ray.o + ray.d * hit.t;
    switch (p.shape) {
        case Shape::Triangle: {
            const Triangle& t = triangles[p.index];
            s.p = t.p + t.e1 * hit.u + t.e2 * hit.v;
            s.ng = normalize(cross(t.e1, t.e2));
            s.ns = s.ng;
            if (t.smooth) {
                s.ns = normalize(t.n0 * (1 - hit.u - hit.v) + t.n1 * hit.u + t.n2 * hit.v);
                if (dot(s.ns, s.ng) < 0) s.ng = -s.ng;
            }
            break;
        }
        case Shape::Sphere: {
            const Sphere& q = spheres[p.index];
            s.ng = s.ns = normalize(s.p - q.c);
            s.p = q.c + s.ng * q.r;
            break;
        }
        case Shape::Quad: s.ng = s.ns = quads[p.index].n; break;
        case Shape::Lens: {
            const Lens& l = lenses[p.index];
            V3 c = hit.second ? l.c1 : l.c0;
            s.ng = s.ns = normalize(s.p - c);
            s.p = c + s.ng * (hit.second ? l.r1 : l.r0);
            break;
        }
        case Shape::Torus: {
            const Torus& t = tori[p.index];
            V3 q = s.p - t.c;
            float h = dot(q, t.axis);
            V3 ring = normalize(q - t.axis * h) * t.R;
            s.ng = s.ns = normalize(q - ring);
            s.p = t.c + ring + s.ng * t.r;
            break;
        }
    }
    return s;
}

}  // namespace pm
