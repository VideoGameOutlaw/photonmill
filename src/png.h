#pragma once
#include <cstdint>
#include <string>
#include <vector>

namespace pm {

// Deflate with LZ77 and the fixed Huffman code; inflate handles every block type.
std::vector<uint8_t> zlibCompress(const std::vector<uint8_t>& data);
std::vector<uint8_t> zlibDecompress(const std::vector<uint8_t>& data);
uint32_t crc32(const uint8_t* p, size_t n, uint32_t crc = 0);

std::vector<uint8_t> encodePng(int w, int h, const std::vector<uint8_t>& rgb);
// Decodes 8-bit RGB, non-interlaced. Throws std::runtime_error on anything else or on corruption.
std::vector<uint8_t> decodePng(const std::vector<uint8_t>& png, int& w, int& h);

}  // namespace pm
