#pragma once

#include "vec3.hpp"

// Light paths around a black hole that may spin (Kerr metric).
// Units: G = c = mass = 1. The spin axis is +y, and a positive spin turns from
// +z towards +x. Positions use Kerr-Schild coordinates, which stay well behaved
// at the event horizon.

struct Photon {
    Vec3 position;
    Vec3 momentum;  // the photon's energy, as seen from far away, is always 1

    // Angular momentum about the spin axis. It never changes along a path.
    double spin_momentum() const { return position.z * momentum.x - position.x * momentum.z; }
};

class BlackHole {
public:
    // Spin runs from -1 to 1 and must be strictly between them.
    explicit BlackHole(double spin);

    double spin() const { return spin_; }
    double horizon() const;

    // Distance label used in the Kerr formulas. Without spin it is simply the
    // distance from the centre.
    double radius(Vec3 position) const;

    Vec3 velocity(const Photon& photon) const;

    // Zero for a real light ray, so it measures the error of a computed path.
    double null_error(const Photon& photon) const;

    // Moves the photon along its path (fourth-order Runge-Kutta).
    Photon step(const Photon& photon, double size) const;

    // A step size that shrinks near the black hole, where paths curve most.
    double step_size(const Photon& photon) const;

    bool swallowed(const Photon& photon) const;

    // Follows a ray until it falls in (returns true) or gets far away (false).
    // The photon is left at its final position.
    bool falls_in(Photon& photon, double far_away) const;

private:
    double spin_;
};

// Someone hovering at a fixed point, who can look in any direction.
class Observer {
public:
    // Throws std::invalid_argument where hovering is impossible.
    Observer(const BlackHole& hole, Vec3 position);

    // The light ray leaving in the direction the observer sees as `direction`.
    Photon look(Vec3 direction) const;

    // Frequency this observer measures for light of frequency 1 far away.
    double blueshift() const { return blueshift_; }

private:
    Vec3 position_;
    Vec3 axes_[3];   // directions the observer sees as outward and two sideways
    Vec3 momenta_[3];
    Vec3 rest_momentum_;
    double energies_[3];
    double blueshift_;
};
