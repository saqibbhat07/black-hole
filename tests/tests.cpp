#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

#include "check.hpp"
#include "disc.hpp"
#include "geodesic.hpp"
#include "png.hpp"
#include "render.hpp"

// Aims a ray so that, without gravity, it would pass this far from the centre.
bool captured(double aim) {
    Photon photon{{aim, 0, 1000}, {0, 0, -1}};
    return falls_in(photon, 2000);
}

// Theory: light aimed closer than 3 * sqrt(3) = 5.196 falls in.
void capture_limit() {
    double in = 4, out = 7;
    for (int i = 0; i < 40; ++i) {
        const double middle = (in + out) / 2;
        (captured(middle) ? in : out) = middle;
    }
    check_close(in, 3 * std::sqrt(3.0), 2e-3, "capture distance");
}

// Theory: light passing far away bends by 4 / b + 15 pi / (4 b^2).
void weak_bending() {
    constexpr double b = 200;
    constexpr double start = 1e6;
    Photon photon{{b, 0, start}, {0, 0, -1}};
    check(!falls_in(photon, start), "light should escape");
    const double angle = std::atan2(-photon.velocity.x, -photon.velocity.z);
    check_close(angle, 4 / b + 15 * std::acos(-1.0) / (4 * b * b), 2e-5, "bending angle");
}

// Light can circle the black hole at radius 3, though not for long.
void photon_sphere() {
    Photon photon = launch({3, 0, 0}, {0, 0, 1});
    for (int i = 0; i < 100; ++i) {
        photon = step(photon, 0.05);
        check_close(length(photon.position), 3, 1e-4, "orbit radius");
    }
}

// Theory gives the exact size of the shadow for an observer at any distance.
void shadow_size() {
    for (const double r : {4.0, 10.0, 40.0}) {
        const double edge = std::asin(3 * std::sqrt(3.0) * std::sqrt(1 - 2 / r) / r);
        for (const double side : {0.995, 1.005}) {
            const double angle = edge * side;
            Photon photon = launch({0, 0, r}, {std::sin(angle), 0, -std::cos(angle)});
            check(falls_in(photon, 200) == (side < 1), "shadow edge at r = " + std::to_string(r));
        }
    }
}

void redshift() {
    // Light leaving straight up is only slowed clocks: sqrt(1 - 3 / r).
    const Photon up{{10, 0, 0}, {0, -1, 0}};
    check_close(frequency_shift(up), std::sqrt(0.7), 1e-12, "seen from above");
    // Gas at (10, 0, 0) moves towards -z. The camera is that way for a traced
    // ray moving towards +z, so the light should arrive bluer.
    const Photon approaching = launch({10, 0, 0}, {0, 0, 1});
    const Photon receding = launch({10, 0, 0}, {0, 0, -1});
    // Compare with special relativity for a hovering observer beside the gas.
    const double speed = std::sqrt(1 / (10.0 - 2));
    const double doppler = std::sqrt((1 + speed) / (1 - speed));
    check_close(frequency_shift(approaching), std::sqrt(0.8) * doppler, 1e-12, "approaching");
    check_close(frequency_shift(receding), std::sqrt(0.8) / doppler, 1e-12, "receding");
}

void blackbody_colours() {
    const Vec3 white = blackbody(6500);
    check_close(white.x, 1, 1e-9, "red at 6500 K");
    check_close(white.z, 1, 1e-9, "blue at 6500 K");
    check(blackbody(3000).x > 2 * blackbody(3000).z, "cool is red");
    check(blackbody(15000).z > blackbody(15000).x, "hot is blue");
}

// The side of the disc moving towards the camera must look brighter.
void disc_asymmetry() {
    constexpr int width = 64, height = 36;
    const auto light = render_light({}, width, height, 1);
    double left = 0, right = 0;
    for (int row = 0; row < height; ++row) {
        for (int column = 0; column < width; ++column) {
            const double value = light[static_cast<std::size_t>(row * width + column)].y;
            check(std::isfinite(value) && value >= 0, "light must be a sensible number");
            (column < width / 2 ? left : right) += value;
        }
    }
    check(left > 2 * right, "approaching side should be brighter");
}

void png_format() {
    const auto png = encode_png({1, 1, {255, 0, 0}});
    const std::vector<std::uint8_t> end{0, 0, 0, 0, 'I', 'E', 'N', 'D', 0xAE, 0x42, 0x60, 0x82};
    check(std::vector<std::uint8_t>(png.end() - 12, png.end()) == end, "last chunk and checksum");
}

int main(int argc, char** argv) {
    return run_test(argc, argv,
                    {{"capture_limit", capture_limit},
                     {"weak_bending", weak_bending},
                     {"photon_sphere", photon_sphere},
                     {"shadow_size", shadow_size},
                     {"redshift", redshift},
                     {"blackbody", blackbody_colours},
                     {"disc_asymmetry", disc_asymmetry},
                     {"png_format", png_format}});
}
