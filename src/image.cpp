#include "image.h"
#include <cstdio>
#include <fstream>
#include <stdexcept>
#include "spectrum.h"

namespace pm {

V3 gamutMap(const V3& c) {
    float m = std::min({c.x, c.y, c.z});
    if (m >= 0) return c;
    float y = 0.2126729f * c.x + 0.7151522f * c.y + 0.0721750f * c.z;
    if (y <= 0) return {0, 0, 0};
    float t = y / (y - m);
    V3 g(y, y, y);
    return maxv(g + (c - g) * t, V3(0, 0, 0));
}
Image xyzToRgbImage(const Image& xyz, float exposure) {
    Image r(xyz.w, xyz.h);
    for (size_t i = 0; i < xyz.px.size(); ++i) r.px[i] = gamutMap(xyzToLinearSrgb(xyz.px[i] * exposure));
    return r;
}
// Rational fit of a filmic curve (Narkowicz 2015), with the usual 0.6 input scale.
float filmic(float x) {
    x *= 0.6f;
    return clampf(x * (2.51f * x + 0.03f) / (x * (2.43f * x + 0.59f) + 0.14f), 0, 1);
}
float srgbEncode(float x) { return x <= 0.0031308f ? 12.92f * x : 1.055f * std::pow(x, 1 / 2.4f) - 0.055f; }

std::vector<uint8_t> toneMap(const Image& im) {
    std::vector<uint8_t> out(im.px.size() * 3);
    for (size_t i = 0; i < im.px.size(); ++i) {
        // Ordered dither of one code value hides banding in smooth gradients.
        int x = int(i % im.w), y = int(i / im.w);
        float n = 52.9829189f * std::fmod(0.06711056f * x + 0.00583715f * y, 1.0f);
        n -= std::floor(n);
        for (int c = 0; c < 3; ++c)
            out[i * 3 + c] = uint8_t(clampf(srgbEncode(filmic(im.px[i][c])) * 255 + n, 0, 255));
    }
    return out;
}

static void blurAxis(Image& im, float sigma, bool horizontal) {
    int r = std::max(1, int(std::ceil(sigma * 3)));
    std::vector<float> k(r + 1);
    float s = 0;
    for (int i = 0; i <= r; ++i) { k[i] = std::exp(-0.5f * sqr(i / sigma)); s += i ? 2 * k[i] : k[i]; }
    for (float& v : k) v /= s;
    Image out(im.w, im.h);
    for (int y = 0; y < im.h; ++y)
        for (int x = 0; x < im.w; ++x) {
            V3 a;
            for (int i = -r; i <= r; ++i) {
                int xx = horizontal ? std::max(0, std::min(im.w - 1, x + i)) : x;
                int yy = horizontal ? y : std::max(0, std::min(im.h - 1, y + i));
                a += im.at(xx, yy) * k[std::abs(i)];
            }
            out.at(x, y) = a;
        }
    im.px.swap(out.px);
}
void bloom(Image& im, float f) {
    if (f <= 0) return;
    Image sum(im.w, im.h);
    const float sig[3] = {0.003f, 0.011f, 0.04f}, wt[3] = {0.5f, 0.3f, 0.2f};
    for (int k = 0; k < 3; ++k) {
        Image b = im;
        for (V3& p : b.px) p = minv(p, V3(60, 60, 60));
        blurAxis(b, sig[k] * im.w, true);
        blurAxis(b, sig[k] * im.w, false);
        for (size_t i = 0; i < sum.px.size(); ++i) sum.px[i] += b.px[i] * wt[k];
    }
    for (size_t i = 0; i < im.px.size(); ++i) im.px[i] = im.px[i] * (1 - f) + sum.px[i] * f;
}

void writeFile(const std::string& path, const std::vector<uint8_t>& d) {
    std::ofstream o(path, std::ios::binary);
    if (!o || !o.write(reinterpret_cast<const char*>(d.data()), std::streamsize(d.size()))) throw std::runtime_error("cannot write " + path);
}
std::vector<uint8_t> readFile(const std::string& path) {
    std::ifstream i(path, std::ios::binary);
    if (!i) throw std::runtime_error("cannot read " + path);
    return {std::istreambuf_iterator<char>(i), {}};
}
void writePfm(const std::string& path, const Image& im) {
    std::string head = "PF\n" + std::to_string(im.w) + " " + std::to_string(im.h) + "\n-1.0\n";
    std::vector<uint8_t> d(head.begin(), head.end());
    for (int y = im.h - 1; y >= 0; --y)
        for (int x = 0; x < im.w; ++x)
            for (int c = 0; c < 3; ++c) {
                float f = im.at(x, y)[c];
                uint32_t u;
                std::memcpy(&u, &f, 4);
                for (int s = 0; s < 32; s += 8) d.push_back(uint8_t(u >> s));
            }
    writeFile(path, d);
}
Image readPfm(const std::string& path) {
    auto d = readFile(path);
    int w = 0, h = 0, n = 0;
    float scale = 0;
    std::string s(d.begin(), d.begin() + std::min<size_t>(d.size(), 64));
    if (std::sscanf(s.c_str(), "PF\n%d %d\n%f%n", &w, &h, &scale, &n) != 3 || scale >= 0) throw std::runtime_error("pfm: unsupported header");
    size_t off = size_t(n) + 1;
    if (d.size() != off + size_t(w) * h * 12) throw std::runtime_error("pfm: wrong size");
    Image im(w, h);
    for (int y = h - 1; y >= 0; --y)
        for (int x = 0; x < w; ++x) {
            float f[3];
            for (float& v : f) {
                uint32_t u = 0;
                for (int b = 0; b < 4; ++b) u |= uint32_t(d[off++]) << (8 * b);
                std::memcpy(&v, &u, 4);
            }
            im.at(x, y) = V3(f[0], f[1], f[2]);
        }
    return im;
}

}  // namespace pm
