#pragma once
#include <vector>
#include "bvh.h"

namespace pm {

enum class Shape : uint8_t { Triangle, Sphere, Quad, Lens, Torus };

struct Triangle {
    V3 p, e1, e2;
    V3 n0, n1, n2;  // shading normals, all zero when flat
    bool smooth = false;
};
struct Sphere { V3 c; float r; };
struct Quad { V3 p, u, v, n; float area; };
// Solid biconvex lens: the intersection of two balls.
struct Lens {
    V3 c0, c1;
    float r0, r1;
    Aabb box;
    static Lens make(const V3& center, const V3& axis, float radius0, float radius1, float semiDiameter);
};
// Torus rendered by sphere tracing its signed distance function.
struct Torus { V3 c, axis; float R, r; };

struct Prim {
    Shape shape;
    uint32_t index;
    int material = 0;
    int light = -1;
};
struct Hit {
    float t = kInf;
    uint32_t prim = ~0u;
    float u = 0, v = 0;
    bool second = false;  // lens: which ball was hit
};
struct Surface {
    V3 p, ng, ns;  // ng always points out of the shape
};

class Geometry {
public:
    std::vector<Triangle> triangles;
    std::vector<Sphere> spheres;
    std::vector<Quad> quads;
    std::vector<Lens> lenses;
    std::vector<Torus> tori;
    std::vector<Prim> prims;

    void addTriangle(const V3& a, const V3& b, const V3& c, int mat);
    void addTriangle(const V3& a, const V3& b, const V3& c, const V3& na, const V3& nb, const V3& nc, int mat);
    int addSphere(const V3& c, float r, int mat);
    int addQuad(const V3& p, const V3& u, const V3& v, int mat);
    void addLens(const Lens& l, int mat);
    void addTorus(const Torus& t, int mat);

    void build();
    bool intersect(Ray& ray, Hit& hit) const;
    bool intersectBrute(Ray& ray, Hit& hit) const;
    bool occluded(const V3& o, const V3& d, float tmax) const;
    Surface surface(const Ray& ray, const Hit& hit) const;
    Aabb primBounds(const Prim& p) const;
    const Aabb& bounds() const { return bvh_.bounds(); }
    const Bvh& bvh() const { return bvh_; }

private:
    Bvh bvh_;
    bool hitPrim(uint32_t id, Ray& ray, Hit& hit) const;
};

}  // namespace pm
