#include "sky.hpp"

#include <algorithm>
#include <cmath>

#include "disc.hpp"
#include "noise.hpp"

namespace {

// Splits the sky into small cells, some of which hold one star.
Vec3 stars(Vec3 d, int cells, double chance, double brightness, int seed) {
    // Project onto the faces of a cube, which keeps cells about equally big.
    const double ax = std::abs(d.x), ay = std::abs(d.y), az = std::abs(d.z);
    const double largest = std::max({ax, ay, az});
    int face = 0;
    double u = 0, v = 0;
    if (largest == ax) {
        face = d.x > 0 ? 0 : 1;
        u = d.y / ax;
        v = d.z / ax;
    } else if (largest == ay) {
        face = d.y > 0 ? 2 : 3;
        u = d.x / ay;
        v = d.z / ay;
    } else {
        face = d.z > 0 ? 4 : 5;
        u = d.x / az;
        v = d.y / az;
    }
    u = (u + 1) * cells / 2;
    v = (v + 1) * cells / 2;
    const int cu = static_cast<int>(std::floor(u));
    const int cv = static_cast<int>(std::floor(v));
    const int key = seed + 100 * face;
    if (hash(cu, cv, key) > chance) {
        return {0, 0, 0};
    }
    const double x = u - cu - (0.25 + 0.5 * hash(cu, cv, key + 1));
    const double y = v - cv - (0.25 + 0.5 * hash(cu, cv, key + 2));
    const double size = 0.05;
    const double power = 0.15 + std::pow(hash(cu, cv, key + 3), 6);
    const double kelvin = 3500 + 8000 * hash(cu, cv, key + 4);
    const Vec3 colour = blackbody(kelvin);
    const double strongest = std::max({colour.x, colour.y, colour.z});
    return (brightness * power * std::exp(-(x * x + y * y) / (size * size)) / strongest) * colour;
}

}  // namespace

Vec3 sky(Vec3 d) {
    const Vec3 pole = normalise({0.45, 0.8, 0.35});
    const double height = dot(d, pole);
    const double band = std::exp(-height * height / 0.045);

    const double around = std::atan2(dot(d, normalise(cross(pole, {0, 0, 1}))),
                                     dot(d, normalise(cross(pole, cross(pole, {0, 0, 1}))))) /
                          (2 * std::acos(-1.0));
    double cloud = 0;
    double weight = 0.5;
    int scale = 8;
    for (int octave = 0; octave < 5; ++octave) {
        cloud += weight * noise(around * scale, height * scale * 0.6, scale, 50 + octave);
        weight *= 0.55;
        scale *= 2;
    }
    const double haze = band * std::pow(cloud, 2.2);
    return stars(d, 90, 0.25, 5.0, 1) + stars(d, 200, 0.15 + 0.5 * band, 2.5, 2) +
           haze * Vec3{0.30, 0.20, 0.45};
}
