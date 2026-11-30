#pragma once
#include <string>
#include <vector>
#include "geometry.h"

namespace pm {

// Rotation (degrees, applied X then Y then Z), uniform scale and translation.
struct Transform {
    V3 rotate{0, 0, 0}, at{0, 0, 0};
    float scale = 1;
    V3 dir(const V3& v) const;
    V3 point(const V3& p) const { return dir(p) * scale + at; }
};

struct Mesh {
    struct Face { int v[3]; int n[3]; };
    std::vector<V3> pos, nrm;
    std::vector<Face> faces;
    void emit(Geometry& g, const Transform& t, int mat) const;
};

// Convex polyhedron given as half-spaces dot(n, p) <= d; facets are fan triangulated and flat.
struct Plane { V3 n; float d; };
Mesh convexFromPlanes(const std::vector<Plane>& planes);
Mesh boxMesh(const V3& size, float bevel = 0);
Mesh prismMesh(float side, float height, float bevel = 0);  // equilateral, axis along y, resting on y = 0
Mesh brilliantMesh();                            // round brilliant, girdle radius 1, girdle near y = 0
Mesh stepCutMesh();                              // emerald style octagonal step cut
// Surface of revolution about y through (radius, height) control points, Catmull-Rom smoothed.
Mesh latheMesh(const std::vector<std::pair<float, float>>& profile, int segments, int subdivisions);
// Wavefront OBJ: v, vn and polygonal f records. Throws std::runtime_error with file:line.
Mesh loadObj(const std::string& path, bool smooth);

}  // namespace pm
