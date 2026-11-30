#include "render.h"
#include "test.h"
using namespace pm;

static Scene scene(const std::string& s) { return parseScene(s, "test.pm", ""); }
static V3 mean(const Image& im) {
    V3 m;
    for (const V3& p : im.px) m += p;
    return m / float(im.px.size());
}
static RenderOptions opts(int spp, int depth, double photons = 0) {
    RenderOptions o;
    o.threads = 4;
    o.spp = spp;
    o.photons = photons;
    o.path.maxDepth = depth;
    return o;
}
static double relDiff(double a, double b) { return std::fabs(a - b) / std::max(1e-9, 0.5 * (a + b)); }

TEST(render, "MIS, light-only and BSDF-only estimators share one mean") {
    Scene sc = scene(R"(
film width 24 height 24
camera eye 0 2 5 look 0 0.6 0 fov 50
material w diffuse color 0.7 0.6 0.5
material g metal gold rough 0.5
material c coated color 0.2 0.4 0.6 rough 0.4
quad at -5 0 -5 u 0 0 10 v 10 0 0 material w
sphere at -0.8 0.8 0 radius 0.8 material g
sphere at 1 0.7 0.2 radius 0.7 material c
quad at -2 4 -2 u 4 0 0 v 0 0 4 emit d65 power 2
sphere at 2.5 2 1 radius 0.5 emit blackbody 3000 power 4
env uniform 0.15 0.2 0.3
)");
    double y[3];
    Strategy st[3] = {Strategy::Mis, Strategy::LightOnly, Strategy::BsdfOnly};
    for (int i = 0; i < 3; ++i) {
        RenderOptions o = opts(1024, 6);
        o.path.strategy = st[i];
        y[i] = mean(render(sc, o).camera).y;
    }
    CHECK(y[0] > 0.05);
    CHECK(relDiff(y[0], y[1]) < 0.015);
    CHECK(relDiff(y[0], y[2]) < 0.015);
}
TEST(render, "path tracing alone equals path tracing plus light-traced caustics") {
    Scene sc = scene(R"(
film width 24 height 24
camera eye 0 3 6 look 0 0.3 0 fov 45
material w diffuse color 0.7 0.7 0.7
material glass dielectric sf11
material mirror metal silver
quad at -4 0 -4 u 0 0 8 v 8 0 0 material w
sphere at -0.9 1.1 0 radius 0.8 material glass
box size 0.8 0.8 0.8 rotate 20 30 0 at 1.2 0.8 0.5 material mirror
quad at -1.5 5 -1.5 u 3 0 0 v 0 0 3 emit d65 power 5
)");
    V3 a = mean(render(sc, opts(4096, 7)).camera);
    auto r = render(sc, opts(1024, 7, 4e6));
    V3 b = mean(r.camera), c = mean(r.light);
    CHECK(c.y > 0.05 * b.y);  // the caustic class is a real share of the light
    for (int k = 0; k < 3; ++k) CHECK(relDiff(a[k], b[k] + c[k]) < 0.02);
}
TEST(render, "light tracing partition holds in fog, through a bubble and with an open iris") {
    Scene sc = scene(R"(
film width 20 height 20
camera eye 0 2 6 look 0 0.8 0 fov 45 aperture 0.25 blades 6
medium haze scatter 0.08 0.08 0.1 absorb 0.02 0.02 0.02 g 0.3
fog haze
material w diffuse color 0.7 0.7 0.7
material glass dielectric 1.5
material film bubble thickness 350
quad at -4 0 -4 u 0 0 8 v 8 0 0 material w
sphere at -0.9 1.1 0 radius 0.8 material glass
sphere at 0.9 1.1 0 radius 0.7 material film
quad at -1.5 4 -1.5 u 3 0 0 v 0 0 3 emit d65 power 5
)");
    V3 a = mean(render(sc, opts(4096, 8)).camera);
    auto r = render(sc, opts(1024, 8, 3e6));
    V3 b = mean(r.camera) + mean(r.light);
    for (int k = 0; k < 3; ++k) CHECK(relDiff(a[k], b[k]) < 0.025);
}
static void furnace(const std::string& body, float expect, float tol, int depth = 64) {
    Scene sc = scene("film width 12 height 12\ncamera eye 0 0 4 look 0 0 0 fov 25\nenv uniform 1 1 1\n" + body);
    V3 e = spdToXyz(illuminantFromRgb(V3(1, 1, 1)));
    V3 m = mean(render(sc, opts(512, depth)).camera);
    CHECK_NEAR(m.y / e.y, expect, tol);
}
TEST(render, "scene furnace: white diffuse, lossless glass, bubble and scattering medium vanish") {
    furnace("material w diffuse color 1 1 1\nsphere at 0 0 0 radius 1.2 material w\n", 1, 0.01f);
    furnace("material g dielectric bk7\nsphere at 0 0 0 radius 1.2 material g\n", 1, 0.02f);
    furnace("material g dielectric diamond\nbrilliant scale 1.2 rotate 30 0 0 at 0 0 0 material g\n", 1, 0.05f, 200);
    furnace("material b bubble thickness 500\nsphere at 0 0 0 radius 1.2 material b\n", 1, 0.01f);
    furnace("medium m scatter 1 1 1 g 0.6\nmaterial g dielectric 1.0001 medium m\nsphere at 0 0 0 radius 1.2 material g\n", 1, 0.02f, 400);
}
TEST(render, "Beer-Lambert attenuation through an index-matched absorbing slab") {
    // The camera looks straight down the 2-unit slab; sigma = 0.4 everywhere.
    Scene sc = scene(R"(
film width 8 height 8
camera eye 0 0 40 look 0 0 0 fov 0.5
medium m absorb 0.4 0.4 0.4
material g dielectric 1.00001 medium m
box size 6 6 2 at 0 0 0 material g
env uniform 1 1 1
)");
    V3 m = mean(render(sc, opts(256, 12)).camera), e = spdToXyz(illuminantFromRgb(V3(1, 1, 1)));
    CHECK_NEAR(m.y / e.y, std::exp(-0.8), 0.004);
}
TEST(render, "sphere light irradiance has the closed form") {
    // A point below a sphere light receives E = pi L sin^2(theta); Lambert reflects rho E / pi.
    Scene sc = scene(R"(
film width 4 height 4
camera eye 0 0.5 3 look 0 0 0 fov 0.1
material w diffuse color 0.5 0.5 0.5
quad at -5 0 -5 u 0 0 10 v 10 0 0 material w
sphere at 0 4 0 radius 1.5 emit d65 power 3
)");
    V3 m = mean(render(sc, opts(1024, 2)).camera);
    CHECK_NEAR(m.y, 0.5 * 3 * (1.5 * 1.5) / 16.0, 2e-3);
}
TEST(render, "collimated quad light: irradiance inside the beam and darkness outside") {
    const char* fmt = R"(
film width 4 height 4
camera eye %s 3 2 look %s 0 0 fov 0.1
material w diffuse color 0.5 0.5 0.5
quad at -5 0 -5 u 0 0 10 v 10 0 0 material w
quad at -1 4 -1 u 2 0 0 v 0 0 2 emit d65 power 1000 cone 0.5
)";
    char in[512], out[512];
    std::snprintf(in, sizeof in, fmt, "0", "0");
    std::snprintf(out, sizeof out, fmt, "2", "2");
    double s = std::sin(0.5 * kPi / 180);
    CHECK_NEAR(mean(render(scene(in), opts(512, 2)).camera).y / (0.5 * 1000 * s * s), 1, 0.01);
    CHECK(mean(render(scene(out), opts(64, 2)).camera).y == 0);
}
TEST(render, "Henyey-Greenstein is normalised with mean cosine g") {
    for (float g : {-0.5f, 0.0f, 0.7f}) {
        double s = 0, c = 0, ms = 0;
        const int n = 4000;
        for (int i = 0; i < n; ++i) {
            float x = -1 + (i + 0.5f) * 2 / n;
            s += phaseHg(x, g) * 2 * kPi * 2 / n;
            c += x * phaseHg(x, g) * 2 * kPi * 2 / n;
            ms += dot(samplePhaseHg({0, 0, 1}, g, {(i + 0.5f) / n, 0.3f}), V3(0, 0, 1)) / n;
        }
        CHECK_NEAR(s, 1, 1e-3);
        CHECK_NEAR(c, g, 1e-3);
        CHECK_NEAR(ms, g, 1e-3);
    }
}
TEST(render, "camera connection inverts ray generation") {
    Camera c;
    c.eye = {1, 2, 5}; c.look = {0, 0.5f, 0}; c.aperture = 0.2f; c.blades = 5; c.focus = 4; c.width = 300; c.height = 200;
    c.finalize();
    for (uint32_t i = 0; i < 200; ++i) {
        Sampler s(1, i);
        P2 p = s.get2D(), lens = s.get2D();
        float px = p.x * 300, py = p.y * 200, qx, qy, imp;
        Ray r = c.generate(px, py, lens);
        V3 lp;
        CHECK(c.connect(r.o + r.d * (1 + 6 * s.get1D()), lens, qx, qy, lp, imp));
        CHECK_NEAR(qx, px, 0.02); CHECK_NEAR(qy, py, 0.02);
        CHECK_NEAR(length(lp - r.o), 0, 1e-6);
        CHECK(imp > 0);
    }
}
TEST(render, "polygonal iris samples are uniform over the polygon") {
    Camera c;
    c.aperture = 1; c.blades = 6;
    double xx = 0, mx = 0, maxR = 0;
    const int n = 1 << 14;
    int inside = 0;
    for (int i = 0; i < n; ++i) {
        Sampler s(1, uint32_t(i));
        float x, y;
        c.sampleIris(s.get2D(), x, y);
        mx += x / n; xx += (x * x + y * y) / n;
        maxR = std::max(maxR, double(x * x + y * y));
        inside += x * x + y * y < 0.25;
    }
    CHECK(maxR <= 1.0001);
    CHECK_NEAR(mx, 0, 0.01);
    CHECK_NEAR(xx, 5.0 / 12, 0.005);  // polar second moment of a regular hexagon with circumradius 1
    CHECK_NEAR(double(inside) / n, kPi * 0.25 / (1.5 * std::sqrt(3.0)), 0.01);
}
TEST(render, "result does not depend on the thread count") {
    const char* s = "film width 20 height 16\ncamera eye 0 1 4 look 0 0 0\nmaterial w diffuse\nsphere at 0 0 0 radius 1 material w\nenv uniform 1 1 1\n";
    RenderOptions a = opts(16, 4), b = a;
    a.threads = 1;
    b.threads = 3;
    Image x = render(scene(s), a).camera, y = render(scene(s), b).camera;
    int diff = 0;
    for (size_t i = 0; i < x.px.size(); ++i) diff += x.px[i].x != y.px[i].x || x.px[i].y != y.px[i].y || x.px[i].z != y.px[i].z;
    CHECK(diff == 0);
}
TEST(render, "adaptive sampling spends fewer samples and keeps the mean") {
    Scene sc = scene("film width 64 height 64\ncamera eye 0 1 4 look 0 0 0\nmaterial w diffuse\nsphere at 0 0 0 radius 0.5 material w\n"
                     "quad at -1 3 -1 u 2 0 0 v 0 0 2 emit d65 power 4\nenv uniform 0.5 0.5 0.5\n");
    RenderOptions a = opts(256, 4), b = a;
    b.threshold = 0.03f;
    auto x = render(sc, a), y = render(sc, b);
    CHECK(y.cameraPaths < x.cameraPaths * 3 / 4);
    CHECK(relDiff(mean(x.camera).y, mean(y.camera).y) < 0.01);
}
TEST(render, "denoiser lowers the error and keeps the mean") {
    Scene sc = scene("film width 64 height 64\ncamera eye 0 1 4 look 0 0 0\nmaterial w diffuse color 0.6 0.5 0.4\nsphere at 0 0 0 radius 1 material w\n"
                     "quad at -4 -1 -4 u 0 0 8 v 8 0 0 material w\nquad at -1 3 -1 u 2 0 0 v 0 0 2 emit d65 power 4\n");
    auto noisy = render(sc, opts(16, 4));
    Image ref = render(sc, opts(1024, 4)).camera;
    Image d = denoise(noisy, noisy.camera, noisy.variance, sc.camera.eye, 4, 3, 4);
    double en = 0, ed = 0;
    for (size_t i = 0; i < ref.px.size(); ++i) { en += length2(noisy.camera.px[i] - ref.px[i]); ed += length2(d.px[i] - ref.px[i]); }
    CHECK_NEAR(ed / en, 0, 0.6);
    CHECK(relDiff(mean(d).y, mean(noisy.camera).y) < 0.02);
}
