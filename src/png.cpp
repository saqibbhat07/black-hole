#include "png.hpp"

#include <algorithm>
#include <cstddef>
#include <string>

namespace {

using Bytes = std::vector<std::uint8_t>;

void put_big_endian(Bytes& out, std::uint32_t value) {
    for (int shift = 24; shift >= 0; shift -= 8) {
        out.push_back(static_cast<std::uint8_t>(value >> shift));
    }
}

std::uint32_t crc32(const Bytes& data, std::size_t start) {
    std::uint32_t crc = 0xFFFFFFFFu;
    for (std::size_t i = start; i < data.size(); ++i) {
        crc ^= data[i];
        for (int bit = 0; bit < 8; ++bit) {
            crc = (crc >> 1) ^ ((crc & 1) ? 0xEDB88320u : 0u);
        }
    }
    return ~crc;
}

void put_chunk(Bytes& out, const std::string& type, const Bytes& data) {
    put_big_endian(out, static_cast<std::uint32_t>(data.size()));
    const std::size_t start = out.size();
    out.insert(out.end(), type.begin(), type.end());
    out.insert(out.end(), data.begin(), data.end());
    put_big_endian(out, crc32(out, start));
}

// Wraps data in the zlib format using "stored" (uncompressed) blocks.
Bytes zlib_store(const Bytes& data) {
    Bytes out{0x78, 0x01};
    std::size_t position = 0;
    do {
        const std::size_t size = std::min<std::size_t>(data.size() - position, 65535);
        const bool last = position + size == data.size();
        out.push_back(last ? 1 : 0);
        out.push_back(static_cast<std::uint8_t>(size));
        out.push_back(static_cast<std::uint8_t>(size >> 8));
        out.push_back(static_cast<std::uint8_t>(~size));
        out.push_back(static_cast<std::uint8_t>(~size >> 8));
        for (std::size_t i = 0; i < size; ++i) {
            out.push_back(data[position + i]);
        }
        position += size;
    } while (position < data.size());

    std::uint32_t a = 1, b = 0;  // Adler-32 checksum
    for (const std::uint8_t byte : data) {
        a = (a + byte) % 65521;
        b = (b + a) % 65521;
    }
    put_big_endian(out, (b << 16) | a);
    return out;
}

}  // namespace

std::vector<std::uint8_t> encode_png(const Image& image) {
    Bytes out{0x89, 'P', 'N', 'G', '\r', '\n', 0x1A, '\n'};

    Bytes header;
    put_big_endian(header, static_cast<std::uint32_t>(image.width));
    put_big_endian(header, static_cast<std::uint32_t>(image.height));
    for (const std::uint8_t value : {8, 2, 0, 0, 0}) {  // 8 bits per channel, RGB
        header.push_back(value);
    }
    put_chunk(out, "IHDR", header);

    const std::size_t row_size = 3 * static_cast<std::size_t>(image.width);
    Bytes rows;
    for (std::size_t start = 0; start < image.pixels.size(); start += row_size) {
        rows.push_back(0);  // each row starts with its filter type: none
        for (std::size_t i = 0; i < row_size; ++i) {
            rows.push_back(image.pixels[start + i]);
        }
    }
    put_chunk(out, "IDAT", zlib_store(rows));
    put_chunk(out, "IEND", {});
    return out;
}
