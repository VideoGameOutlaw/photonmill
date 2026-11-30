#include "bsdf.h"
#include "fresnel.h"
#include "light.h"
#include "mesh.h"
#include "test.h"
using namespace pm;

static V3 rnd(Sampler& s) { P2 a = s.get2D(); float b = s.get1D(); return V3(a.x, a.y, b) * 2 - V3(1, 1, 1); }

TEST(geometry, "BVH agrees with brute force on a mixed scene") {
    Geometry g;
    for (uint32_t i = 0; i < 300; ++i) {
        Sampler s(1, i);
        V3 p = rnd(s) * 5.0f;
        if (i % 3 == 0) g.addTriangle(p, p + rnd(s), p + rnd(s), 0);
        else if (i % 3 == 1) g.addSphere(p, 0.05f + 0.3f * s.get1D(), 0);
        else if (i % 6 == 2) g.addQuad(p, rnd(s), rnd(s), 0);
        else if (i % 12 == 5) g.addLens(Lens::make(p, rnd(s), 0.8f, 1.1f, 0.4f), 0);
        else g.addTorus({p, normalize(rnd(s)), 0.4f, 0.1f}, 0);
    }
    brilliantMesh().emit(g, Transform{}, 0);
    g.build();
    int hits = 0, bad = 0;
    for (uint32_t i = 0; i < 20000; ++i) {
        Sampler s(2, i);
        Ray a{rnd(s) * 7.0f, normalize(rnd(s)), kInf}, b = a;
        Hit ha, hb;
        bool x = g.intersect(a, ha), y = g.intersectBrute(b, hb);
        if (x != y || (x && std::fabs(ha.t - hb.t) > 1e-4f * (1 + hb.t))) ++bad;
        bool occ = g.occluded(b.o, b.d, 3.0f);
        if (occ != (y && hb.t < 3.0f)) ++bad;
        hits += x;
    }
    CHECK(hits > 1000);
    CHECK(bad == 0);
}
TEST(geometry, "BVH keeps every primitive once") {
    std::vector<Aabb> boxes;
    for (uint32_t i = 0; i < 5000; ++i) { Sampler s(3, i); Aabb b; V3 p = rnd(s); b.grow(p); b.grow(p + V3(0.01f, 0.01f, 0.01f)); boxes.push_back(b); }
    Bvh bvh;
    bvh.build(boxes);
    std::vector<int> seen(boxes.size(), 0);
    for (auto& n : bvh.nodes())
        for (int k = 0; k < 4; ++k)
            for (int c = 0; c < n.count[k]; ++c) ++seen[bvh.order()[~n.child[k] + c]];
    int bad = 0;
    for (int s : seen) bad += s != 1;
    CHECK(bad == 0);
    // Degenerate input: coincident boxes must still terminate.
    std::vector<Aabb> same(1000, boxes[0]);
    bvh.build(same);
    CHECK(bvh.nodes().size() > 0);
}
TEST(geometry, "surface normals are unit, outward and match the shape") {
    Geometry g;
    g.addSphere({0, 0, 0}, 2, 0);
    g.addTorus({{6, 0, 0}, {0, 1, 0}, 1, 0.25f}, 0);
    g.addLens(Lens::make({-6, 0, 0}, {0, 0, 1}, 2, 3, 1), 0);
    g.build();
    auto shoot = [&](V3 o, V3 d) { Ray r{o, d, kInf}; Hit h; CHECK(g.intersect(r, h)); return g.surface(r, h); };
    Surface s = shoot({0, 0, 5}, {0, 0, -1});
    CHECK_NEAR(s.p.z, 2, 1e-5); CHECK_NEAR(s.ng.z, 1, 1e-6);
    s = shoot({7, 5, 0}, {0, -1, 0});
    CHECK_NEAR(s.p.y, 0.25, 1e-3); CHECK_NEAR(s.ng.y, 1, 1e-3);
    s = shoot({-6, 0, 5}, {0, 0, -1});
    // Sagitta of the first (radius 2) surface above the rim plane.
    CHECK_NEAR(s.p.z, 2 - std::sqrt(3.0), 1e-4); CHECK_NEAR(s.ng.z, 1, 1e-5);
    s = shoot({-6, 0, -5}, {0, 0, 1});
    CHECK_NEAR(s.p.z, -(3 - std::sqrt(8.0)), 1e-4); CHECK_NEAR(s.ng.z, -1, 1e-5);
    Ray miss{{6, 5, 0}, {0, -1, 0}, kInf};
    Hit h;
    CHECK(!g.intersect(miss, h));  // through the hole of the torus
}
static double meshVolume(const Mesh& m, int* open) {
    double v = 0;
    V3 area;
    for (auto& f : m.faces) {
        V3 a = m.pos[f.v[0]], b = m.pos[f.v[1]], c = m.pos[f.v[2]];
        v += dot(a, cross(b, c)) / 6;
        area += cross(b - a, c - a);
    }
    *open = length(area) > 1e-3f;  // a closed surface has zero net area vector
    return v;
}
TEST(geometry, "generated solids are closed, outward and have the right volume") {
    int open;
    CHECK_NEAR(meshVolume(boxMesh({2, 3, 4}), &open), 24, 1e-3); CHECK(!open);
    CHECK_NEAR(meshVolume(prismMesh(2, 5), &open), std::sqrt(3.0) / 4 * 4 * 5, 1e-3); CHECK(!open);
    // Twelve chamfers of cross-section b^2/2, minus the overlap at the corners.
    double bv = meshVolume(boxMesh({2, 2, 2}, 0.1f), &open); CHECK(!open);
    CHECK_NEAR(bv, 8 - 12 * 2 * 0.005, 0.01);
    double v = meshVolume(brilliantMesh(), &open); CHECK(!open); CHECK(v > 0.8 && v < 1.8);
    v = meshVolume(stepCutMesh(), &open); CHECK(!open); CHECK(v > 1);
    // A straight lathe profile is a cylinder of radius 1 and height 2.
    Mesh cyl = latheMesh({{0, 0}, {0, 0}, {1, 0}, {1, 0}, {1, 2}, {1, 2}, {0, 2}, {0, 2}}, 256, 4);
    CHECK_NEAR(meshVolume(cyl, &open), 2 * kPi, 2e-2); CHECK(!open);
    for (auto& f : cyl.faces) {
        V3 n = cross(cyl.pos[f.v[1]] - cyl.pos[f.v[0]], cyl.pos[f.v[2]] - cyl.pos[f.v[0]]);
        if (length(n) > 1e-6f) CHECK(dot(n, cyl.nrm[f.n[0]]) > 0);
    }
}
TEST(geometry, "minimum deviation through the traced prism matches the analytic angle per wavelength") {
    // sin((D + A) / 2) = n sin(A / 2) with A = 60 degrees at symmetric passage.
    Geometry g;
    prismMesh(2, 4).emit(g, Transform{}, 0);
    g.build();
    for (const char* glassName : {"bk7", "sf11"})
        for (float lam : {430.f, 550.f, 680.f}) {
            float n = float(glassIndex(glassName, lam));
            float expect = 2 * std::asin(n * 0.5f) - kPi / 3;
            // Faces have normals at 90, 210 and 330 degrees: enter on 210, leave on 330.
            float inc = std::asin(n * 0.5f), a = radians(210);
            V3 nIn(std::cos(a), 0, std::sin(a));
            V3 tan(-std::sin(a), 0, std::cos(a));  // toward +x, -z
            V3 best = nIn * -std::cos(inc);
            V3 d;
            float dev = -1;
            for (float sgn : {1.f, -1.f}) {
                d = best + tan * (sgn * std::sin(inc));
                V3 wt;
                if (!refract(-d, nIn, n, wt, nullptr)) continue;
                V3 start = nIn * (1 / std::sqrt(3.0f)) + V3(0, 2, 0);  // centre of the entry face
                Ray r{start - nIn * 1e-3f, normalize(wt), kInf};
                Hit h;
                if (!g.intersect(r, h)) continue;
                Surface s = g.surface(r, h);
                V3 out;
                if (!refract(-r.d, s.ng, n, out, nullptr)) continue;
                dev = std::acos(clampf(dot(normalize(out), normalize(d)), -1, 1));
                CHECK_NEAR(dev, expect, 2e-4);
            }
            CHECK(dev > 0);
        }
    CHECK(glassIndex("sf11", 430) > glassIndex("sf11", 680));
}
TEST(geometry, "light samples agree with lightPdf and the solid angle") {
    Geometry g;
    int q = g.addQuad({-1, 3, -1}, {2, 0, 0}, {0, 0, 2}, 0);  // normal -y
    int s = g.addSphere({4, 1, 0}, 0.8f, 0);
    g.build();
    Light lq, ls;
    lq.prim = q; lq.shape = Shape::Quad; lq.radiance = Spd(1.0f);
    ls.prim = s; ls.shape = Shape::Sphere; ls.radiance = Spd(1.0f);
    Waves w = Waves::sample(0.2f);
    V3 p(0.3f, 0, 0.2f);
    for (const Light* l : {&lq, &ls}) {
        double solid = 0;
        const int n = 1 << 14;
        for (int i = 0; i < n; ++i) {
            Sampler smp(7, uint32_t(i));
            LightSample k;
            if (!sampleLight(*l, g, p, smp.get2D(), w, k)) continue;
            solid += 1.0 / k.pdf / n;
            Ray r{p, k.wi, kInf};
            Hit h;
            if (i % 64 == 0 && g.intersect(r, h)) {
                Surface sf = g.surface(r, h);
                CHECK_NEAR(h.t, k.dist, 2e-3);
                CHECK_NEAR(lightPdf(*l, g, p, sf.p, sf.ng, k.wi, h.t) / k.pdf, 1, 5e-3);
            }
        }
        // Reference: fraction of uniform directions that hit the light.
        double ref = 0;
        const int m = 1 << 17;
        for (int i = 0; i < m; ++i) {
            Sampler smp(8, uint32_t(i));
            P2 u = smp.get2D();
            Ray r{p, sphericalDir(1 - 2 * u.x, 2 * kPi * u.y), kInf};
            Hit h;
            if (g.intersect(r, h) && int(h.prim) == l->prim) ref += 4 * kPi / m;
        }
        CHECK_NEAR(solid / ref, 1, 0.01);
    }
}
TEST(geometry, "environment pdf integrates to one and matches the sampled density") {
    Environment e;
    e.present = true;
    e.zenith = {0.2f, 0.4f, 0.9f}; e.horizon = {0.9f, 0.8f, 0.7f}; e.ground = {0.1f, 0.1f, 0.1f};
    e.sunDir = {0.3f, 0.7f, 0.2f}; e.sunCos = std::cos(radians(4)); e.sunColor = {200, 180, 150};
    e.build();
    double s = 0, est = 0, ref = 0;
    const int n = 1 << 18;
    for (int i = 0; i < n; ++i) {
        Sampler smp(4, uint32_t(i));
        P2 u = smp.get2D();
        V3 d = sphericalDir(1 - 2 * u.x, 2 * kPi * u.y);
        s += e.pdf(d) * 4 * kPi / n;
        ref += e.rgb(d).y * 4 * kPi / n;
        float pdf;
        V3 k = e.sample(smp.get2D(), pdf);
        if (i % 1024 == 0) CHECK_NEAR(e.pdf(k) / pdf, 1, 2e-2);
        est += e.rgb(k).y / pdf / n;
    }
    CHECK_NEAR(s, 1, 0.02);
    CHECK_NEAR(est / ref, 1, 0.02);
}
TEST(geometry, "lens focuses paraxial rays at the lensmaker distance") {
    Geometry g;
    const float R = 10, h = 1, n = 1.5f;
    g.addLens(Lens::make({0, 0, 0}, {1, 0, 0}, R, R, h), 0);
    g.build();
    Ray r{{-5, 0.05f, 0}, {1, 0, 0}, kInf};
    for (int k = 0; k < 2; ++k) {
        Hit hit;
        CHECK(g.intersect(r, hit));
        Surface s = g.surface(r, hit);
        V3 wt;
        CHECK(refract(-r.d, s.ng, n, wt, nullptr));
        r = {offsetPoint(s.p, s.ng, wt), normalize(wt), kInf};
    }
    float t = -r.o.y / r.d.y, f = r.o.x + t * r.d.x;
    float d = 2 * (R - std::sqrt(R * R - h * h));  // thickness
    double fl = 1 / ((n - 1) * (2 / R - (n - 1) * d / (n * R * R)));
    double bfd = fl * (1 - (n - 1) * d / (n * R));
    CHECK_NEAR(f, d / 2 + bfd, 0.05);
}
