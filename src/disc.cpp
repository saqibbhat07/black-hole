#include "disc.hpp"

#include <algorithm>
#include <cmath>

#include "noise.hpp"

namespace {

const double pi = std::acos(-1.0);

// Brightness of the hottest gas, before any frequency shift. Like a camera
// setting, it keeps the picture well exposed whatever temperature is chosen.
constexpr double hottest_brightness = 1.25;

// Time for gas to turn through one radian is the inverse of this.
double orbit_rate(double r, double spin) { return 1 / (std::pow(r, 1.5) + spin); }

// Streaks of thicker and thinner gas, carried round by the orbit.
double streaks(double r, double angle, double turned_by, int seed) {
    const double turned = (angle - turned_by) / (2 * pi);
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
double density(double r, double angle, double rate, double time) {
    double total = 0;
    double weights = 0;
    for (int copy = 0; copy < 2; ++copy) {
        double phase = time / pattern_period + 0.5 * copy;
        phase -= std::floor(phase);
        const double weight = 1 - std::abs(2 * phase - 1);
        total += weight * streaks(r, angle, rate * (phase - 0.5) * pattern_period, 10 * copy);
        weights += weight * weight;
    }
    // Averaging two patterns lowers the contrast, so restore it.
    return 0.5 + (total - 0.5) / std::sqrt(weights);
}

}  // namespace

double innermost_orbit(double spin) {
    // Formula from Bardeen, Press and Teukolsky (1972).
    const double z1 = 1 + std::cbrt(1 - spin * spin) * (std::cbrt(1 + spin) + std::cbrt(1 - spin));
    const double z2 = std::sqrt(3 * spin * spin + z1 * z1);
    const double change = std::sqrt((3 - z1) * (3 + z1 + 2 * z2));
    return 3 + z2 - (spin < 0 ? -change : change);
}

double frequency_shift(const Photon& ray, double r, double spin) {
    // The real light moves opposite to the traced ray, hence the minus sign.
    const double momentum = -ray.spin_momentum();
    const double drag = spin / std::pow(r, 1.5);
    // How fast the gas's clock runs, compared with one far away.
    const double clock = std::sqrt(1 - 3 / r + 2 * drag) / (1 + drag);
    return clock / (1 - orbit_rate(r, spin) * momentum);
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

// Standard thin-disc profile: zero at the inner edge, hottest just outside.
double Disc::temperature(double r) const {
    const double flux = (1 - std::sqrt(inner_ / r)) / (r * r * r);
    // The largest flux is at r = 49/36 of the inner radius.
    const double peak_r = inner_ * 49 / 36;
    const double peak = (1.0 / 7) / (peak_r * peak_r * peak_r);
    return hottest_ * std::pow(std::max(flux, 0.0) / peak, 0.25);
}

Disc::Disc(double spin, double hottest, double exposure)
    : spin_(spin),
      inner_(innermost_orbit(spin)),
      hottest_(hottest),
      exposure_(exposure * hottest_brightness / blackbody(hottest).y) {}

Glow Disc::glow(const Photon& ray, double r, double camera_shift, double time) const {
    if (r <= inner_ || r >= disc_outer) {
        return {};
    }
    // Angle measured the way the gas turns: from +z towards +x.
    const double angle = std::atan2(ray.position.x, ray.position.z);
    const double thickness = density(r, angle, orbit_rate(r, spin_), time);
    const double gas = std::clamp(2.6 * (thickness - 0.5) + 0.55, 0.03, 1.4);
    const double edge = smooth(std::clamp((disc_outer - r) / 12, 0.0, 1.0)) *
                        smooth(std::clamp((r - inner_) / (inner_ / 12), 0.0, 1.0));

    // A black body seen with its frequencies shifted by g is still a black
    // body, but at g times the temperature. This gives colour and brightness.
    const double shift = frequency_shift(ray, r, spin_) * camera_shift;
    const double opacity = std::min(1.0, 1.1 * gas * edge);
    return {exposure_ * gas * edge * blackbody(shift * temperature(r)), opacity};
}
