#pragma once

#include "geodesic.hpp"
#include "vec3.hpp"

// A thin disc of hot gas orbiting in the plane y = 0.

// Closer than this, no circular orbit is stable and the gas falls in.
constexpr double disc_inner = 6.0;
constexpr double disc_outer = 24.0;

// Time after which the animated gas pattern repeats.
constexpr double pattern_period = 240.0;

// Received frequency divided by emitted frequency, for a distant observer.
// Combines the Doppler shift of the orbiting gas with the light's climb out of
// the gravity. The ray is traced backwards, from the camera to the gas.
double frequency_shift(const Photon& backwards_ray);

// Red, green and blue light given off by a perfect black body, in kelvin.
// Scaled so that 6500 K has a brightness of about 1.
Vec3 blackbody(double temperature);

struct Glow {
    Vec3 light;
    double opacity = 0;
};

// The light seen where a ray crosses the disc.
Glow disc_glow(const Photon& backwards_ray, double camera_shift, double time);
