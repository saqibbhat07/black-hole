#pragma once

#include "geodesic.hpp"
#include "vec3.hpp"

// A thin disc of hot gas orbiting in the plane y = 0.

// Closer than this, no circular orbit is stable and the gas falls in. It is 6
// without spin, and smaller when the hole spins the same way as the gas.
double innermost_orbit(double spin);

constexpr double disc_outer = 24.0;

// Time after which the animated gas pattern repeats.
constexpr double pattern_period = 240.0;

// Received frequency divided by emitted frequency, for a distant observer.
// Combines the Doppler shift of the orbiting gas with the light's climb out of
// the gravity. The ray is traced backwards, from the camera to the gas.
double frequency_shift(const Photon& backwards_ray, double r, double spin);

// Red, green and blue light given off by a perfect black body, in kelvin.
// Scaled so that 6500 K has a brightness of about 1.
Vec3 blackbody(double temperature);

struct Glow {
    Vec3 light;
    double opacity = 0;
};

// The gas around a black hole of the given spin. `hottest` is the temperature
// of the hottest gas in kelvin, which must be at least 1000.
class Disc {
public:
    Disc(double spin, double hottest, double exposure);

    // The light seen where a ray crosses the disc at radius r.
    Glow glow(const Photon& backwards_ray, double r, double camera_shift, double time) const;

private:
    double temperature(double r) const;

    double spin_;
    double inner_;
    double hottest_;
    double exposure_;
};
