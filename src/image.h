#pragma once
#include <string>
#include <vector>
#include "vecmath.h"

namespace pm {

struct Image {
    int w = 0, h = 0;
    std::vector<V3> px;
    Image() = default;
    Image(int ww, int hh) : w(ww), h(hh), px(size_t(ww) * hh) {}
    V3& at(int x, int y) { return px[size_t(y) * w + x]; }
    const V3& at(int x, int y) const { return px[size_t(y) * w + x]; }
};

// Spectral colours fall outside sRGB: mixes toward the pixel's own luminance until nothing is negative.
V3 gamutMap(const V3& linearRgb);
Image xyzToRgbImage(const Image& xyz, float exposure);
void bloom(Image& rgb, float fraction);
std::vector<uint8_t> toneMap(const Image& linearRgb);
float filmic(float x);
float srgbEncode(float x);
void writePfm(const std::string& path, const Image& rgb);
Image readPfm(const std::string& path);
void writeFile(const std::string& path, const std::vector<uint8_t>& data);
std::vector<uint8_t> readFile(const std::string& path);

}  // namespace pm
