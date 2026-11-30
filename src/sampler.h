#pragma once
#include "vecmath.h"

namespace pm {

inline uint32_t reverseBits(uint32_t x) {
    x = ((x >> 1) & 0x55555555u) | ((x & 0x55555555u) << 1);
    x = ((x >> 2) & 0x33333333u) | ((x & 0x33333333u) << 2);
    x = ((x >> 4) & 0x0f0f0f0fu) | ((x & 0x0f0f0f0fu) << 4);
    x = ((x >> 8) & 0x00ff00ffu) | ((x & 0x00ff00ffu) << 8);
    return (x >> 16) | (x << 16);
}
inline uint32_t hashMix(uint32_t x) {
    x ^= x >> 16; x *= 0x7feb352du;
    x ^= x >> 15; x *= 0x846ca68bu;
    return x ^ (x >> 16);
}
inline uint32_t hashCombine(uint32_t a, uint32_t b) {
    return hashMix(a ^ (b * 0x9e3779b9u + 0x7f4a7c15u + (a << 6) + (a >> 2)));
}

// First two Sobol dimensions as 32-bit fixed point. The first is van der Corput. The second
// multiplies the index by the Pascal matrix modulo 2, whose Kronecker structure makes the
// product a superset-XOR transform of the index bits.
inline uint32_t sobol0(uint32_t i) { return reverseBits(i); }
inline uint32_t sobol1(uint32_t x) {
    x ^= (x >> 1) & 0x55555555u;
    x ^= (x >> 2) & 0x33333333u;
    x ^= (x >> 4) & 0x0f0f0f0fu;
    x ^= (x >> 8) & 0x00ff00ffu;
    x ^= (x >> 16) & 0x0000ffffu;
    return reverseBits(x);
}
// Hash based nested uniform (Owen) scrambling, Laine-Karras with Vegdahl's constants.
inline uint32_t owenScramble(uint32_t x, uint32_t seed) {
    x = reverseBits(x);
    x ^= x * 0x3d20adeau;
    x += seed;
    x *= (seed >> 16) | 1u;
    x ^= x * 0x05526c56u;
    x ^= x * 0x53a22864u;
    return reverseBits(x);
}
inline float toUnit(uint32_t x) { return std::min(x * 0x1p-32f, kOneMinusEps); }

struct P2 { float x, y; };

// Padded 2D Owen-scrambled Sobol: every dimension pair gets its own shuffle of the sample index
// and its own scramble, so pairs are individually stratified and mutually decorrelated.
class Sampler {
public:
    Sampler(uint32_t pixelSeed, uint32_t index) : seed_(hashMix(pixelSeed)), index_(index) {}
    P2 get2D() {
        uint32_t h = hashCombine(seed_, dim_++);
        uint32_t i = owenScramble(index_, h);
        return {toUnit(owenScramble(sobol0(i), hashMix(h ^ 0xa511e9b3u))),
                toUnit(owenScramble(sobol1(i), hashMix(h ^ 0x63d83595u)))};
    }
    float get1D() {
        uint32_t h = hashCombine(seed_, dim_++);
        uint32_t i = owenScramble(index_, h);
        return toUnit(owenScramble(sobol0(i), hashMix(h ^ 0xa511e9b3u)));
    }

private:
    uint32_t seed_, index_, dim_ = 0;
};

}  // namespace pm
