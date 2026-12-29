#pragma once

#include <cstdint>
#include <vector>

struct Image {
    int width = 0;
    int height = 0;
    std::vector<std::uint8_t> pixels;  // red, green, blue, row by row
};

// Encodes the image as a PNG file, without compressing it.
std::vector<std::uint8_t> encode_png(const Image& image);
