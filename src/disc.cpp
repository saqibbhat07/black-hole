#include "disc.hpp"

#include <algorithm>
#include <cmath>

#include "noise.hpp"

namespace {

const double pi = std::acos(-1.0);
constexpr double hottest = 3200;    // kelvin, chosen for its colour
constexpr double exposure = 80.0;  // like a camera setting: brightens the gas

// Standard thin-disc profile: zero at the inner edge, hottest just outside.
double temperature(double r) {
    const double flux = (1 - std::sqrt(disc_inner / r)) / (r * r * r);
    // The largest flux is at r = 49/36 of the inner radius.
    constexpr double peak_r = disc_inner * 49 / 36;
    const double peak = (1.0 / 7) / (peak_r * peak_r * peak_r);
    return hottest * std::pow(std::max(flux, 0.0) / peak, 0.25);
}

// Streaks of thicker and thinner gas, carried round by the orbit.
double streaks(double r, double angle, double age, int seed) {
    const double turned = (angle - age * std::pow(r, -1.5)) / (2 * pi);
    double total = 0;
    double weight = 0.5;
    int around = 5;
    double across = 1.6;
    for (int octave = 0; octave < 5; ++octave) {
        total += weight * noise(turned * around, r * across, around, seed + octave);
        weight *= 0.55;
        around *= 2;
        across *= 2;
    }
    return total / 1.05;
}

// Inner gas orbits faster, so any pattern winds up tightly over time. Fading
// between two copies that restart at different moments hides that and loops.
double density(double r, double angle, double time) {
    double total = 0;
    double weights = 0;
    for (int copy = 0; copy < 2; ++copy) {
        double phase = time / pattern_period + 0.5 * copy;
        phase -= std::floor(phase);
        const double weight = 1 - std::abs(2 * phase - 1);
        total += weight * streaks(r, angle, (phase - 0.5) * pattern_period, 10 * copy);
        weights += weight * weight;
    }
    // Averaging two patterns lowers the contrast, so restore it.
    return 0.5 + (total - 0.5) / std::sqrt(weights);
}

}  // namespace

double frequency_shift(const Photon& ray) {
    const double r = length(ray.position);
    const double orbit_rate = std::pow(r, -1.5);
    // The gas turns anticlockwise seen from above (+y). The real light moves
    // opposite to the traced ray, hence the minus sign.
    const double momentum = -cross(ray.position, ray.velocity).y;
    return std::sqrt(1 - 3 / r) / (1 - orbit_rate * momentum);
}

Vec3 blackbody(double kelvin) {
    if (kelvin < 300) {
        return {0, 0, 0};
    }
    // Planck's law at one wavelength for each colour, in nanometres.
    const auto planck = [kelvin](double wavelength) {
        const double x = 1.438777e7 / wavelength;
        return std::pow(550 / wavelength, 5) * std::expm1(x / 6500) / std::expm1(x / kelvin);
    };
    // Weights make 6500 K look white, as it does on a standard screen.
    const Vec3 light{planck(610), planck(550), planck(465)};
    return {light.x / std::pow(550.0 / 610, 5), light.y, light.z / std::pow(550.0 / 465, 5)};
}

Glow disc_glow(const Photon& ray, double camera_shift, double time) {
    const double r = length(ray.position);
    if (r <= disc_inner || r >= disc_outer) {
        return {};
    }
    // Angle measured the way the gas turns: from +z towards +x.
    const double angle = std::atan2(ray.position.x, ray.position.z);
    const double gas = std::clamp(2.6 * (density(r, angle, time) - 0.5) + 0.55, 0.03, 1.4);
    const double edge = smooth(std::clamp((disc_outer - r) / 12, 0.0, 1.0)) *
                        smooth(std::clamp((r - disc_inner) / 0.5, 0.0, 1.0));

    // A black body seen with its frequencies shifted by g is still a black
    // body, but at g times the temperature. This gives colour and brightness.
    const double shift = frequency_shift(ray) * camera_shift;
    const double opacity = std::min(1.0, 1.1 * gas * edge);
    return {exposure * gas * edge * blackbody(shift * temperature(r)), opacity};
}
