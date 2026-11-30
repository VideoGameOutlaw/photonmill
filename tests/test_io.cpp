#include <cstdio>
#include <string>
#include "image.h"
#include "mesh.h"
#include "png.h"
#include "sampler.h"
#include "scene.h"
#include "test.h"
using namespace pm;

TEST(io, "crc32 check value") {
    const char* s = "123456789";
    CHECK(crc32(reinterpret_cast<const uint8_t*>(s), 9) == 0xCBF43926u);
}
TEST(io, "zlib round trip on empty, constant, periodic and random data") {
    std::vector<std::vector<uint8_t>> cases(5);
    cases[1].assign(100000, 7);
    for (int i = 0; i < 70000; ++i) cases[2].push_back(uint8_t((i % 251) * 3));
    uint32_t h = 1;
    for (int i = 0; i < 50000; ++i) { h = hashMix(h + 1); cases[3].push_back(uint8_t(h)); }
    for (int i = 0; i < 90000; ++i) { h = hashMix(h + 1); cases[4].push_back(uint8_t((h & 7) ? i / 300 : h >> 8)); }
    for (auto& c : cases) CHECK(zlibDecompress(zlibCompress(c)) == c);
    CHECK(zlibCompress(cases[1]).size() < 1000);
}
TEST(io, "inflate reads stored and dynamic blocks written by another implementation") {
    // A hand-written stored block, then zlib.compress(..., 9) output from Python's zlib.
    std::vector<uint8_t> stored{0x78, 0x01, 0x01, 0x05, 0x00, 0xfa, 0xff, 'p', 'r', 'i', 's', 'm', 0, 0, 0, 0};
    uint32_t a = 1, b = 0;
    for (char c : std::string("prism")) { a += uint8_t(c); b += a; }
    uint32_t ad = (b << 16) | a;
    for (int k = 0; k < 4; ++k) stored[12 + k] = uint8_t(ad >> (24 - 8 * k));
    auto r = zlibDecompress(stored);
    CHECK(std::string(r.begin(), r.end()) == "prism");
    std::vector<uint8_t> dyn{
        0x78,0xda,0xd5,0xcf,0x01,0x0d,0x00,0x31,0x08,0x03,0x40,0x6d,0x30,0xd8,0x74,0xd0,0xa4,0x34,0xa9,0x7f,
        0x01,0xaf,0xe3,0xcf,0xc1,0x05,0x58,0xda,0x67,0x9e,0xc1,0xb5,0x52,0x6e,0x4c,0xd0,0xb5,0x7a,0xc4,0x01,
        0xaf,0x36,0xcd,0x1e,0x84,0x55,0xf2,0xc3,0x1c,0xfa,0xae,0x92,0x68,0x30,0xb4,0x65,0xbe,0xc1,0xb1,0xae,
        0x9c,0x98,0xa6,0x63,0x55,0xc4,0x03,0x8f,0xf6,0x9a,0x39,0x68,0x2b,0xe4,0xc2,0x3c,0xfa,0xac,0x2e,0x91,
        0x60,0x6b,0xc3,0xac,0xc1,0xb3,0x8e,0x7c,0x31,0x49,0xf7,0x2a,0x88,0x02,0x9f,0xf6,0x98,0x77,0x90,0x56,
        0xcb,0x81,0x29,0xfa,0xad,0x0e,0x71,0xc1,0xd4,0xb6,0x19,0x83,0xb2,0x9e,0x7c,0x30,0x97,0xce,0x55,0x13,
        0xf1,0xeb,0xd1,0x07,0x80,0xa4,0x8d,0x0f};
    auto q = zlibDecompress(dyn);
    CHECK(q.size() == 400);
    for (size_t i = 0; i < q.size(); ++i) CHECK(q[i] == uint8_t(i % 3 ? "abcdefghij"[(i * i) % 10] : 65 + i % 7));
}
TEST(io, "corrupt streams are rejected") {
    auto z = zlibCompress(std::vector<uint8_t>(500, 3));
    z[z.size() - 1] ^= 1;
    bool threw = false;
    try { zlibDecompress(z); } catch (const std::runtime_error&) { threw = true; }
    CHECK(threw);
}
TEST(io, "PNG round trip is lossless and checks its checksums") {
    const int w = 67, h = 41;
    std::vector<uint8_t> px(w * h * 3);
    for (int y = 0; y < h; ++y) for (int x = 0; x < w; ++x) for (int c = 0; c < 3; ++c)
        px[(y * w + x) * 3 + c] = uint8_t(c == 0 ? x * 3 : c == 1 ? (y * x) : hashMix(uint32_t(x * 131 + y)) & 255);
    auto png = encodePng(w, h, px);
    int ww, hh;
    CHECK(decodePng(png, ww, hh) == px);
    CHECK(ww == w && hh == h);
    png[png.size() / 2] ^= 0x40;
    bool threw = false;
    try { decodePng(png, ww, hh); } catch (const std::runtime_error&) { threw = true; }
    CHECK(threw);
}
TEST(io, "PFM round trip is exact") {
    Image im(5, 3);
    for (size_t i = 0; i < im.px.size(); ++i) im.px[i] = V3(float(i) * 0.1f, -1.5f, 1e6f + float(i));
    writePfm("photonmill_test.pfm", im);
    Image r = readPfm("photonmill_test.pfm");
    std::remove("photonmill_test.pfm");
    CHECK(r.w == 5 && r.h == 3);
    for (size_t i = 0; i < im.px.size(); ++i) CHECK(r.px[i].x == im.px[i].x && r.px[i].y == im.px[i].y && r.px[i].z == im.px[i].z);
}
TEST(io, "gamut mapping keeps luminance and removes negatives") {
    V3 c(-0.3f, 0.9f, 0.2f), g = gamutMap(c);
    auto y = [](const V3& v) { return 0.2126729f * v.x + 0.7151522f * v.y + 0.0721750f * v.z; };
    CHECK(g.x >= 0 && g.y >= 0 && g.z >= 0);
    CHECK_NEAR(y(g), y(c), 1e-5);
}
static std::string errorOf(const std::string& s) {
    try { parseScene(s, "t.pm", ""); } catch (const ParseError& e) { return e.what(); }
    return "";
}
static bool has(const std::string& a, const std::string& b) { return a.find(b) != std::string::npos; }
TEST(io, "parser errors carry line, column and a suggestion") {
    const std::string ok = "material w diffuse\nsphere at 0 0 0 radius 1 material w\nenv uniform 1 1 1\n";
    CHECK(errorOf(ok).empty());
    auto e = errorOf("material gold metal gold\nsphere at 0 0 0 material gols\n");
    CHECK(has(e, "t.pm:2:26:")); CHECK(has(e, "did you mean 'gold'?"));
    e = errorOf("\n  sphre at 0 0 0\n");
    CHECK(has(e, "t.pm:2:3:")); CHECK(has(e, "'sphere'"));
    CHECK(has(errorOf("film width abc\n"), "t.pm:1:12: expected width, got 'abc'"));
    CHECK(has(errorOf("film width -4\n"), "whole number from 1"));
    CHECK(has(errorOf("camera eye 1 2\n"), "end of statement"));
    CHECK(has(errorOf("material a metal gould\n"), "did you mean 'gold'?"));
    CHECK(has(errorOf("material a dielectric sf12\n"), "did you mean 'sf1"));
    CHECK(has(errorOf("material a diffuse rough 0.2\n"), "does not apply to material type 'diffuse'"));
    CHECK(has(errorOf("material a diffuse color 2 0 0\n"), "0..1"));
    CHECK(has(errorOf("material a diffuse\nmaterial a diffuse\n"), "already defined"));
    CHECK(has(errorOf("material a diffuse\nquad at 0 0 0 u 1 0 0 v 2 0 0 material a\n"), "independent edges"));
    CHECK(has(errorOf("material a diffuse\nsphere at 0 0 0 material a\n"), "no light"));
    CHECK(has(errorOf("fog mist\nsphere at 0 0 0 emit d65\n"), "unknown medium 'mist'"));
    CHECK(has(errorOf(""), "no geometry"));
    CHECK(has(errorOf("material w diffuse\n"
                      "quad at 0 0 0\n+ u 1 0 0\n+ w 0 1 0 material w\n"), "t.pm:4:3:"));  // continuation keeps its own line
}
TEST(io, "OBJ loading: negative indices, quads, normals and errors") {
    const char* f = "photonmill_test.obj";
    auto put = [&](const std::string& s) { writeFile(f, std::vector<uint8_t>(s.begin(), s.end())); };
    put("# quad\nv 0 0 0\nv 1 0 0\nv 1 1 0\nv 0 1 0\nvn 0 0 1\nf -4//1 -3//1 -2//1 -1//1\n");
    Mesh m = loadObj(f, false);
    CHECK(m.faces.size() == 2 && m.pos.size() == 4);
    CHECK(m.faces[1].v[0] == 0 && m.faces[1].v[2] == 3 && m.faces[0].n[0] == 0);
    put("v 0 0 0\nv 1 0 0\nf 1 2 9\n");
    std::string err;
    try { loadObj(f, false); } catch (const std::runtime_error& e) { err = e.what(); }
    CHECK(has(err, ":3: vertex index out of range"));
    std::remove(f);
}
TEST(io, "every shipped scene parses") {
    for (const char* n : {"prism", "gems", "cornell", "still_life", "corridor"}) {
        Scene s = loadScene(std::string(PHOTONMILL_SOURCE_DIR) + "/scenes/" + n + ".pm");
        CHECK(s.geometry.prims.size() > 4);
    }
}
