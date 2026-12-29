#pragma once

#include "geodesic.hpp"
#include "vec3.hpp"

// A disc of hot gas orbiting around the plane y = 0.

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
double frequency_shift(double ray_spin_momentum, double r, double spin);

// Red, green and blue light given off by a perfect black body, in kelvin.
// Scaled so that 6500 K has a brightness of about 1.
Vec3 blackbody(double temperature);

// Heat given off by each part of the disc's surface, from friction in the gas
// as it slowly drifts inwards. Uses the relativistic formula of Page and Thorne
// (1974), scaled so that it approaches 1 / r^3 far away.
class DiscHeat {
public:
    explicit DiscHeat(double spin);

    // Zero at the innermost orbit and inside it.
    double at(double r) const;
    // The largest value, a little outside the innermost orbit.
    double peak() const { return peak_; }

private:
    double spin_;
    double inner_;
    double roots_[3];
    double weights_[3];
    double peak_;
};

struct Glow {
    Vec3 light;
    double opacity = 0;
};

// Gas at one point of a thick disc.
struct Gas {
    Vec3 light;      // what is seen of it if nothing shows through
    double fog = 0;  // how quickly it blocks light, per unit of the path's parameter
};

// The gas around a black hole of the given spin. `hottest` is the temperature
// of the hottest gas in kelvin, which must be at least 1000. `thickness` is the
// height of the gas as a share of the radius, or 0 for a flat disc.
class Disc {
public:
    Disc(double spin, double hottest, double exposure, double thickness);

    // The light seen where a ray crosses the disc at radius r.
    Glow glow(const Photon& backwards_ray, double r, double camera_shift, double time) const;

    bool flat() const { return thickness_ == 0; }

    // The rest is for a thick disc.

    // A distance that is safe to move from a point without entering the gas,
    // or 0 if the point is in it.
    double gap(Vec3 position, double r) const;
    // Length over which the gas changes little.
    double detail(double r) const;
    Gas gas_at(Vec3 position, double r, double ray_spin_momentum, double camera_shift,
               double time) const;

private:
    double edge(double r) const;
    double temperature(double r) const;

    double spin_;
    double inner_;
    DiscHeat heat_;
    double hottest_;
    double exposure_;
    double thickness_;
};
