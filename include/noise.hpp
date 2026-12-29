#pragma once

#include <cmath>
#include <cstdint>

// Repeatable random number from 0 to 1 for a grid point.
inline double hash(int x, int y, int z) {
    std::uint32_t h = static_cast<std::uint32_t>(x) * 374761393u +
                      static_cast<std::uint32_t>(y) * 668265263u +
                      static_cast<std::uint32_t>(z) * 2147483647u;
    h = (h ^ (h >> 13)) * 1274126177u;
    h = (h ^ (h >> 16)) * 2246822519u;
    return (h ^ (h >> 13)) / 4294967296.0;
}

inline double smooth(double t) { return t * t * (3 - 2 * t); }
inline double mix(double a, double b, double t) { return a + (b - a) * t; }

// Smooth noise from 0 to 1. It repeats every `wrap` units along x.
inline double noise(double x, double y, int wrap, int seed) {
    const double fx = std::floor(x);
    const double fy = std::floor(y);
    const int x0 = ((static_cast<int>(fx) % wrap) + wrap) % wrap;
    const int x1 = (x0 + 1) % wrap;
    const int y0 = static_cast<int>(fy);
    const double tx = smooth(x - fx);
    const double ty = smooth(y - fy);
    return mix(mix(hash(x0, y0, seed), hash(x1, y0, seed), tx),
               mix(hash(x0, y0 + 1, seed), hash(x1, y0 + 1, seed), tx), ty);
}
