#include "mesh.h"
#include <fstream>
#include <sstream>
#include <stdexcept>

namespace pm {

V3 Transform::dir(const V3& v) const {
    float cx = std::cos(radians(rotate.x)), sx = std::sin(radians(rotate.x));
    float cy = std::cos(radians(rotate.y)), sy = std::sin(radians(rotate.y));
    float cz = std::cos(radians(rotate.z)), sz = std::sin(radians(rotate.z));
    V3 a(v.x, cx * v.y - sx * v.z, sx * v.y + cx * v.z);
    V3 b(cy * a.x + sy * a.z, a.y, -sy * a.x + cy * a.z);
    return {cz * b.x - sz * b.y, sz * b.x + cz * b.y, b.z};
}

void Mesh::emit(Geometry& g, const Transform& t, int mat) const {
    for (const auto& f : faces) {
        V3 p[3], n[3];
        bool smooth = true;
        for (int i = 0; i < 3; ++i) {
            p[i] = t.point(pos[f.v[i]]);
            if (f.n[i] >= 0) n[i] = t.dir(nrm[f.n[i]]);
            else smooth = false;
        }
        if (length2(cross(p[1] - p[0], p[2] - p[0])) == 0) continue;
        if (smooth) g.addTriangle(p[0], p[1], p[2], n[0], n[1], n[2], mat);
        else g.addTriangle(p[0], p[1], p[2], mat);
    }
}

Mesh convexFromPlanes(const std::vector<Plane>& planes) {
    Mesh m;
    for (size_t i = 0; i < planes.size(); ++i) {
        V3 n = normalize(planes[i].n);
        float d = planes[i].d / length(planes[i].n);
        Frame f(n);
        const float big = 100;
        std::vector<V3> poly;
        for (int k = 0; k < 4; ++k) {
            float a = kPi / 4 + k * kPi / 2;
            poly.push_back(n * d + f.s * (big * std::cos(a)) + f.t * (big * std::sin(a)));
        }
        for (size_t j = 0; j < planes.size() && poly.size() >= 3; ++j) {
            if (j == i) continue;
            V3 nj = planes[j].n;
            float dj = planes[j].d;
            std::vector<V3> out;
            for (size_t k = 0; k < poly.size(); ++k) {
                const V3 &a = poly[k], &b = poly[(k + 1) % poly.size()];
                float da = dot(nj, a) - dj, db = dot(nj, b) - dj;
                if (da <= 0) out.push_back(a);
                if ((da < 0 && db > 0) || (da > 0 && db < 0)) out.push_back(a + (b - a) * (da / (da - db)));
            }
            poly.swap(out);
        }
        // Merge points that coincide after clipping.
        std::vector<V3> clean;
        for (const V3& p : poly)
            if (clean.empty() || (length2(p - clean.back()) > 1e-10f && length2(p - clean.front()) > 1e-10f)) clean.push_back(p);
        if (clean.size() < 3) continue;
        int base = int(m.pos.size());
        for (const V3& p : clean) m.pos.push_back(p);
        for (size_t k = 1; k + 1 < clean.size(); ++k)
            m.faces.push_back({{base, base + int(k), base + int(k) + 1}, {-1, -1, -1}});
    }
    return m;
}

// Chamfers every edge shared by two of the given planes, `bevel` measured along each face.
static void addBevels(std::vector<Plane>& p, float bevel) {
    if (bevel <= 0) return;
    const size_t n = p.size();
    for (size_t i = 0; i < n; ++i)
        for (size_t j = i + 1; j < n; ++j) {
            float c = dot(p[i].n, p[j].n);
            if (c < -0.99f) continue;
            // dot(ni + nj, x) at the edge is di + dj; moving `bevel` into a face lowers it by bevel * sin.
            V3 s = p[i].n + p[j].n;
            float len = length(s);
            p.push_back({s / len, (p[i].d + p[j].d - bevel * safeSqrt(1 - c * c)) / len});
        }
}

Mesh boxMesh(const V3& s, float bevel) {
    V3 h = s * 0.5f;
    std::vector<Plane> p{{{1, 0, 0}, h.x}, {{-1, 0, 0}, h.x}, {{0, 1, 0}, h.y}, {{0, -1, 0}, h.y}, {{0, 0, 1}, h.z}, {{0, 0, -1}, h.z}};
    addBevels(p, bevel);
    return convexFromPlanes(p);
}

Mesh prismMesh(float side, float height, float bevel) {
    float inr = side / (2 * std::sqrt(3.0f));
    std::vector<Plane> p{{{0, 1, 0}, height}, {{0, -1, 0}, 0}};
    for (int i = 0; i < 3; ++i) {
        float a = radians(90.0f + 120.0f * i);
        p.push_back({{std::cos(a), 0, std::sin(a)}, inr});
    }
    addBevels(p, bevel);
    return convexFromPlanes(p);
}

static void addFacets(std::vector<Plane>& p, int count, float phase, float tiltDeg, float radius, float y, float sign) {
    float s = std::sin(radians(tiltDeg)), c = std::cos(radians(tiltDeg)) * sign;
    for (int i = 0; i < count; ++i) {
        float a = phase + 2 * kPi * i / count;
        V3 n(s * std::cos(a), c, s * std::sin(a));
        V3 q(radius * std::cos(a), y, radius * std::sin(a));
        p.push_back({n, dot(n, q)});
    }
}

Mesh brilliantMesh() {
    const float table = 0.56f, crown = 34.5f, pav = 40.8f, girdle = 0.02f;
    float ht = girdle + (1 - table) * std::tan(radians(crown));
    std::vector<Plane> p{{{0, 1, 0}, ht}};
    const float o = kPi / 8;  // 22.5 degrees
    addFacets(p, 8, 0, crown, 1, girdle, 1);
    addFacets(p, 8, o, 22.0f, table * std::cos(o), ht, 1);
    addFacets(p, 16, o / 2, 41.0f, 1, girdle + 0.004f, 1);
    addFacets(p, 8, 0, pav, 1, -girdle, -1);
    addFacets(p, 16, o / 2, 42.1f, 1, -girdle - 0.004f, -1);
    for (int i = 0; i < 64; ++i) {
        float a = 2 * kPi * (i + 0.5f) / 64;
        p.push_back({{std::cos(a), 0, std::sin(a)}, 1});
    }
    return convexFromPlanes(p);
}

Mesh stepCutMesh() {
    std::vector<Plane> p{{{0, 1, 0}, 0.36f}, {{0, -1, 0}, 0.95f}};
    auto ring = [&](float tilt, float inset, float y, float sign) {
        float s = std::sin(radians(tilt)), c = std::cos(radians(tilt)) * sign;
        const float hx = 1.0f - inset, hz = 0.74f - inset, cut = 1.36f - inset * 1.2f;
        for (int i = 0; i < 4; ++i) {
            V3 side = i < 2 ? V3(i ? -1 : 1, 0, 0) : V3(0, 0, i == 3 ? -1 : 1);
            float d = i < 2 ? hx : hz;
            p.push_back({V3(side.x * s, c, side.z * s), d * s + y * c});
            float sx = (i & 1) ? -1.f : 1.f, sz = (i & 2) ? -1.f : 1.f, q = std::sqrt(0.5f);
            p.push_back({V3(sx * q * s, c, sz * q * s), cut * q * s + y * c});
        }
    };
    ring(90, 0, 0, 1);
    ring(52, 0, 0.04f, 1);
    ring(38, 0.12f, 0.19f, 1);
    ring(62, 0, -0.04f, -1);
    ring(50, 0.16f, -0.34f, -1);
    ring(40, 0.36f, -0.58f, -1);
    return convexFromPlanes(p);
}

Mesh latheMesh(const std::vector<std::pair<float, float>>& prof, int seg, int sub) {
    std::vector<V3> curve, tang;
    const int n = int(prof.size());
    auto pt = [&](int i) { i = std::max(0, std::min(n - 1, i)); return V3(prof[i].first, prof[i].second, 0); };
    for (int i = 0; i + 1 < n; ++i) {
        V3 a = pt(i - 1), b = pt(i), c = pt(i + 1), d = pt(i + 2);
        // Duplicated control points make a crease.
        if (length2(c - b) < 1e-12f) continue;
        V3 m0 = length2(b - a) < 1e-12f ? (c - b) : (c - a) * 0.5f;
        V3 m1 = length2(d - c) < 1e-12f ? (c - b) : (d - b) * 0.5f;
        for (int k = 0; k <= sub; ++k) {
            float t = float(k) / sub, t2 = t * t, t3 = t2 * t;
            V3 q = b * (2 * t3 - 3 * t2 + 1) + m0 * (t3 - 2 * t2 + t) + c * (3 * t2 - 2 * t3) + m1 * (t3 - t2);
            V3 g = b * (6 * t2 - 6 * t) + m0 * (3 * t2 - 4 * t + 1) + c * (6 * t - 6 * t2) + m1 * (3 * t2 - 2 * t);
            q.x = std::max(0.0f, q.x);
            curve.push_back(q);
            tang.push_back(normalize(g));
        }
    }
    Mesh m;
    const int rows = int(curve.size());
    for (int r = 0; r < rows; ++r)
        for (int s = 0; s < seg; ++s) {
            float a = 2 * kPi * s / seg, c = std::cos(a), z = std::sin(a);
            m.pos.push_back({curve[r].x * c, curve[r].y, curve[r].x * z});
            m.nrm.push_back(normalize(V3(tang[r].y * c, -tang[r].x, tang[r].y * z)));
        }
    for (int r = 0; r + 1 < rows; ++r) {
        if (length2(curve[r + 1] - curve[r]) < 1e-12f) continue;
        for (int s = 0; s < seg; ++s) {
            int a = r * seg + s, b = r * seg + (s + 1) % seg, c = a + seg, d = b + seg;
            m.faces.push_back({{a, c, b}, {a, c, b}});
            m.faces.push_back({{b, c, d}, {b, c, d}});
        }
    }
    return m;
}

Mesh loadObj(const std::string& path, bool smooth) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error(path + ": cannot open OBJ file");
    Mesh m;
    std::string line;
    int ln = 0;
    auto fail = [&](const std::string& msg) { throw std::runtime_error(path + ":" + std::to_string(ln) + ": " + msg); };
    while (std::getline(in, line)) {
        ++ln;
        std::istringstream s(line);
        std::string tag;
        if (!(s >> tag) || tag[0] == '#') continue;
        if (tag == "v" || tag == "vn") {
            V3 p;
            if (!(s >> p.x >> p.y >> p.z)) fail("expected three numbers after '" + tag + "'");
            (tag == "v" ? m.pos : m.nrm).push_back(p);
        } else if (tag == "f") {
            std::vector<std::pair<int, int>> c;
            std::string tok;
            while (s >> tok) {
                int vi = 0, ni = 0;
                try {
                    size_t used = 0;
                    vi = std::stoi(tok, &used);
                    if (used < tok.size() && tok[used] != '/') fail("bad face corner '" + tok + "'");
                    size_t a = tok.find('/');
                    if (a != std::string::npos) {
                        size_t b = tok.find('/', a + 1);
                        if (b != std::string::npos && b + 1 < tok.size()) ni = std::stoi(tok.substr(b + 1));
                    }
                } catch (const std::logic_error&) { fail("bad face corner '" + tok + "'"); }
                vi = vi < 0 ? int(m.pos.size()) + vi : vi - 1;
                ni = ni < 0 ? int(m.nrm.size()) + ni : ni - 1;
                if (vi < 0 || vi >= int(m.pos.size())) fail("vertex index out of range in '" + tok + "'");
                if (ni >= int(m.nrm.size())) fail("normal index out of range in '" + tok + "'");
                c.push_back({vi, ni});
            }
            if (c.size() < 3) fail("a face needs at least three corners");
            for (size_t k = 1; k + 1 < c.size(); ++k)
                m.faces.push_back({{c[0].first, c[k].first, c[k + 1].first}, {c[0].second, c[k].second, c[k + 1].second}});
        }
    }
    if (smooth && m.nrm.empty()) {
        m.nrm.assign(m.pos.size(), V3());
        for (auto& f : m.faces) {
            V3 n = cross(m.pos[f.v[1]] - m.pos[f.v[0]], m.pos[f.v[2]] - m.pos[f.v[0]]);
            for (int i = 0; i < 3; ++i) { m.nrm[f.v[i]] += n; f.n[i] = f.v[i]; }
        }
        for (V3& n : m.nrm) n = normalize(n);
    }
    return m;
}

}  // namespace pm
