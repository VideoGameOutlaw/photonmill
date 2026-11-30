#include "png.h"
#include <cstdlib>
#include <cstring>
#include <stdexcept>

namespace pm {

uint32_t crc32(const uint8_t* p, size_t n, uint32_t crc) {
    static const auto table = [] {
        std::vector<uint32_t> t(256);
        for (uint32_t i = 0; i < 256; ++i) {
            uint32_t c = i;
            for (int k = 0; k < 8; ++k) c = c & 1 ? 0xedb88320u ^ (c >> 1) : c >> 1;
            t[i] = c;
        }
        return t;
    }();
    crc = ~crc;
    for (size_t i = 0; i < n; ++i) crc = table[(crc ^ p[i]) & 255] ^ (crc >> 8);
    return ~crc;
}

static uint32_t adler32(const std::vector<uint8_t>& d) {
    uint32_t a = 1, b = 0;
    for (uint8_t x : d) { a = (a + x) % 65521; b = (b + a) % 65521; }
    return (b << 16) | a;
}

static const int kLenBase[29] = {3, 4, 5, 6, 7, 8, 9, 10, 11, 13, 15, 17, 19, 23, 27, 31, 35, 43, 51, 59, 67, 83, 99, 115, 131, 163, 195, 227, 258};
static const int kLenExtra[29] = {0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5, 0};
static const int kDistBase[30] = {1, 2, 3, 4, 5, 7, 9, 13, 17, 25, 33, 49, 65, 97, 129, 193, 257, 385, 513, 769, 1025, 1537, 2049, 3073, 4097, 6145, 8193, 12289, 16385, 24577};
static const int kDistExtra[30] = {0, 0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6, 7, 7, 8, 8, 9, 9, 10, 10, 11, 11, 12, 12, 13, 13};

namespace {
struct BitWriter {
    std::vector<uint8_t>& out;
    uint32_t acc = 0;
    int n = 0;
    void bits(uint32_t v, int c) {
        acc |= v << n;
        n += c;
        while (n >= 8) { out.push_back(uint8_t(acc)); acc >>= 8; n -= 8; }
    }
    void code(uint32_t v, int c) {  // Huffman codes go most significant bit first
        uint32_t r = 0;
        for (int i = 0; i < c; ++i) r |= ((v >> i) & 1) << (c - 1 - i);
        bits(r, c);
    }
    void symbol(int s) {
        if (s < 144) code(0x30 + s, 8);
        else if (s < 256) code(0x190 + s - 144, 9);
        else if (s < 280) code(s - 256, 7);
        else code(0xc0 + s - 280, 8);
    }
    void flush() { if (n > 0) { out.push_back(uint8_t(acc)); acc = 0; n = 0; } }
};
struct BitReader {
    const std::vector<uint8_t>& d;
    size_t pos;
    uint32_t acc = 0;
    int n = 0;
    uint32_t bits(int c) {
        while (n < c) {
            if (pos >= d.size()) throw std::runtime_error("inflate: unexpected end of data");
            acc |= uint32_t(d[pos++]) << n;
            n += 8;
        }
        uint32_t r = acc & ((1u << c) - 1);
        acc >>= c;
        n -= c;
        return r;
    }
};
struct Huffman {
    int count[16] = {};
    std::vector<int> sym;
    explicit Huffman(const std::vector<int>& len) {
        for (int l : len) ++count[l];
        count[0] = 0;
        int off[16] = {};
        for (int i = 1; i < 16; ++i) off[i] = off[i - 1] + count[i - 1];
        sym.resize(len.size());
        for (size_t s = 0; s < len.size(); ++s) if (len[s]) sym[off[len[s]]++] = int(s);
    }
    int decode(BitReader& r) const {
        int code = 0, first = 0, index = 0;
        for (int l = 1; l < 16; ++l) {
            code |= int(r.bits(1));
            if (code - count[l] < first) return sym[index + code - first];
            index += count[l];
            first = (first + count[l]) << 1;
            code <<= 1;
        }
        throw std::runtime_error("inflate: bad Huffman code");
    }
};
}  // namespace

std::vector<uint8_t> zlibCompress(const std::vector<uint8_t>& d) {
    std::vector<uint8_t> out{0x78, 0x01};
    BitWriter w{out};
    w.bits(1, 1);  // final block
    w.bits(1, 2);  // fixed Huffman
    const int kHash = 1 << 15, kWin = 32768;
    std::vector<int> head(kHash, -1), prev(d.size(), -1);
    const int n = int(d.size());
    auto hash = [&](int i) { return ((d[i] << 10) ^ (d[i + 1] << 5) ^ d[i + 2]) & (kHash - 1); };
    auto insert = [&](int i) { if (i + 2 < n) { int h = hash(i); prev[i] = head[h]; head[h] = i; } };
    for (int i = 0; i < n;) {
        int bestLen = 0, bestDist = 0;
        if (i + 2 < n) {
            int tries = 64;
            for (int c = head[hash(i)]; c >= 0 && i - c <= kWin && tries-- > 0; c = prev[c]) {
                int l = 0;
                while (l < 258 && i + l < n && d[c + l] == d[i + l]) ++l;
                if (l > bestLen) { bestLen = l; bestDist = i - c; if (l == 258) break; }
            }
        }
        if (bestLen >= 4 || (bestLen == 3 && bestDist < 4096)) {
            int k = 28;
            while (kLenBase[k] > bestLen) --k;
            w.symbol(257 + k);
            w.bits(uint32_t(bestLen - kLenBase[k]), kLenExtra[k]);
            int q = 29;
            while (kDistBase[q] > bestDist) --q;
            w.code(uint32_t(q), 5);
            w.bits(uint32_t(bestDist - kDistBase[q]), kDistExtra[q]);
            for (int e = i + bestLen; i < e; ++i) insert(i);
        } else {
            w.symbol(d[i]);
            insert(i++);
        }
    }
    w.symbol(256);
    w.flush();
    uint32_t a = adler32(d);
    for (int s = 24; s >= 0; s -= 8) out.push_back(uint8_t(a >> s));
    return out;
}

std::vector<uint8_t> zlibDecompress(const std::vector<uint8_t>& in) {
    if (in.size() < 6 || (in[0] & 15) != 8 || ((in[0] << 8) | in[1]) % 31) throw std::runtime_error("inflate: bad zlib header");
    BitReader r{in, 2};
    std::vector<uint8_t> out;
    bool last = false;
    while (!last) {
        last = r.bits(1);
        uint32_t type = r.bits(2);
        if (type == 0) {
            r.bits(r.n & 7);
            uint32_t len = r.bits(16), nlen = r.bits(16);
            if (len != (~nlen & 0xffff)) throw std::runtime_error("inflate: stored length mismatch");
            for (uint32_t i = 0; i < len; ++i) out.push_back(uint8_t(r.bits(8)));
            continue;
        }
        if (type == 3) throw std::runtime_error("inflate: reserved block type");
        std::vector<int> ll, dl;
        if (type == 1) {
            for (int i = 0; i < 288; ++i) ll.push_back(i < 144 ? 8 : i < 256 ? 9 : i < 280 ? 7 : 8);
            dl.assign(30, 5);
        } else {
            int hlit = int(r.bits(5)) + 257, hdist = int(r.bits(5)) + 1, hc = int(r.bits(4)) + 4;
            static const int ord[19] = {16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15};
            std::vector<int> cl(19, 0), all;
            for (int i = 0; i < hc; ++i) cl[ord[i]] = int(r.bits(3));
            Huffman h(cl);
            while (int(all.size()) < hlit + hdist) {
                int s = h.decode(r);
                if (s < 16) all.push_back(s);
                else {
                    int v = 0, rep;
                    if (s == 16) {
                        if (all.empty()) throw std::runtime_error("inflate: repeat without previous length");
                        v = all.back();
                        rep = 3 + int(r.bits(2));
                    } else rep = s == 17 ? 3 + int(r.bits(3)) : 11 + int(r.bits(7));
                    while (rep--) all.push_back(v);
                }
            }
            ll.assign(all.begin(), all.begin() + hlit);
            dl.assign(all.begin() + hlit, all.begin() + hlit + hdist);
        }
        Huffman hl(ll), hd(dl);
        for (;;) {
            int s = hl.decode(r);
            if (s == 256) break;
            if (s < 256) { out.push_back(uint8_t(s)); continue; }
            if (s > 285) throw std::runtime_error("inflate: bad length symbol");
            int len = kLenBase[s - 257] + int(r.bits(kLenExtra[s - 257]));
            int q = hd.decode(r);
            if (q > 29) throw std::runtime_error("inflate: bad distance symbol");
            size_t dist = size_t(kDistBase[q]) + r.bits(kDistExtra[q]);
            if (dist > out.size()) throw std::runtime_error("inflate: distance before start");
            for (int i = 0; i < len; ++i) out.push_back(out[out.size() - dist]);
        }
    }
    size_t p = r.pos - size_t(r.n / 8);
    if (p + 4 > in.size()) throw std::runtime_error("inflate: missing checksum");
    uint32_t a = 0;
    for (int i = 0; i < 4; ++i) a = (a << 8) | in[p + i];
    if (a != adler32(out)) throw std::runtime_error("inflate: checksum mismatch");
    return out;
}

static int paeth(int a, int b, int c) {
    int p = a + b - c, pa = std::abs(p - a), pb = std::abs(p - b), pc = std::abs(p - c);
    return pa <= pb && pa <= pc ? a : (pb <= pc ? b : c);
}
static const uint8_t kSig[8] = {137, 80, 78, 71, 13, 10, 26, 10};

std::vector<uint8_t> encodePng(int w, int h, const std::vector<uint8_t>& rgb) {
    const int stride = w * 3;
    if (int(rgb.size()) != stride * h) throw std::runtime_error("encodePng: size mismatch");
    std::vector<uint8_t> raw;
    raw.reserve(size_t(stride + 1) * h);
    std::vector<uint8_t> cand[5];
    for (int y = 0; y < h; ++y) {
        const uint8_t* row = &rgb[size_t(y) * stride];
        const uint8_t* up = y ? row - stride : nullptr;
        long best = -1;
        int pick = 0;
        for (int f = 0; f < 5; ++f) {
            cand[f].resize(stride);
            long sum = 0;
            for (int x = 0; x < stride; ++x) {
                int a = x >= 3 ? row[x - 3] : 0, b = up ? up[x] : 0, c = up && x >= 3 ? up[x - 3] : 0;
                int pred = f == 0 ? 0 : f == 1 ? a : f == 2 ? b : f == 3 ? (a + b) / 2 : paeth(a, b, c);
                cand[f][x] = uint8_t(row[x] - pred);
                sum += std::abs(int(int8_t(cand[f][x])));
            }
            if (best < 0 || sum < best) { best = sum; pick = f; }
        }
        raw.push_back(uint8_t(pick));
        raw.insert(raw.end(), cand[pick].begin(), cand[pick].end());
    }
    std::vector<uint8_t> out(kSig, kSig + 8);
    auto u32 = [](std::vector<uint8_t>& o, uint32_t v) { for (int s = 24; s >= 0; s -= 8) o.push_back(uint8_t(v >> s)); };
    auto chunk = [&](const char* type, const std::vector<uint8_t>& d) {
        u32(out, uint32_t(d.size()));
        std::vector<uint8_t> body(type, type + 4);
        body.insert(body.end(), d.begin(), d.end());
        out.insert(out.end(), body.begin(), body.end());
        u32(out, crc32(body.data(), body.size()));
    };
    std::vector<uint8_t> ihdr;
    u32(ihdr, uint32_t(w));
    u32(ihdr, uint32_t(h));
    for (int v : {8, 2, 0, 0, 0}) ihdr.push_back(uint8_t(v));
    chunk("IHDR", ihdr);
    chunk("sRGB", {0});
    chunk("IDAT", zlibCompress(raw));
    chunk("IEND", {});
    return out;
}

std::vector<uint8_t> decodePng(const std::vector<uint8_t>& p, int& w, int& h) {
    if (p.size() < 8 || std::memcmp(p.data(), kSig, 8)) throw std::runtime_error("png: bad signature");
    auto u32 = [&](size_t i) { return (uint32_t(p[i]) << 24) | (uint32_t(p[i + 1]) << 16) | (uint32_t(p[i + 2]) << 8) | p[i + 3]; };
    std::vector<uint8_t> idat;
    w = h = 0;
    for (size_t i = 8; i + 12 <= p.size();) {
        size_t len = u32(i);
        if (i + 12 + len > p.size()) throw std::runtime_error("png: truncated chunk");
        if (crc32(&p[i + 4], len + 4) != u32(i + 8 + len)) throw std::runtime_error("png: chunk checksum mismatch");
        std::string type(p.begin() + i + 4, p.begin() + i + 8);
        if (type == "IHDR") {
            w = int(u32(i + 8));
            h = int(u32(i + 12));
            if (p[i + 16] != 8 || p[i + 17] != 2 || p[i + 20] != 0) throw std::runtime_error("png: unsupported format");
        } else if (type == "IDAT") idat.insert(idat.end(), p.begin() + i + 8, p.begin() + i + 8 + len);
        i += 12 + len;
    }
    auto raw = zlibDecompress(idat);
    const int stride = w * 3;
    if (raw.size() != size_t(stride + 1) * h) throw std::runtime_error("png: wrong amount of pixel data");
    std::vector<uint8_t> rgb(size_t(stride) * h);
    for (int y = 0; y < h; ++y) {
        int f = raw[size_t(y) * (stride + 1)];
        for (int x = 0; x < stride; ++x) {
            uint8_t* o = &rgb[size_t(y) * stride + x];
            int a = x >= 3 ? o[-3] : 0, b = y ? o[-stride] : 0, c = y && x >= 3 ? o[-stride - 3] : 0;
            int pred = f == 0 ? 0 : f == 1 ? a : f == 2 ? b : f == 3 ? (a + b) / 2 : paeth(a, b, c);
            *o = uint8_t(raw[size_t(y) * (stride + 1) + 1 + x] + pred);
        }
    }
    return rgb;
}

}  // namespace pm
