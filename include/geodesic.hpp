#pragma once

#include "vec3.hpp"

// Light paths around a black hole that does not spin (Schwarzschild metric).
// Units: G = c = mass = 1, so the event horizon is at radius 2.

constexpr double horizon = 2.0;

struct Photon {
    Vec3 position;
    Vec3 velocity;  // change in position per unit of the path parameter
};

// Starts a light ray from an observer who hovers in place. `direction` is the
// unit vector that observer sees. The ray has energy 1 as seen from far away.
Photon launch(Vec3 position, Vec3 direction);

// Moves the photon along its curved path (fourth-order Runge-Kutta).
Photon step(const Photon& photon, double size);

// A step size that shrinks near the black hole, where paths curve most.
double step_size(const Photon& photon);

// Follows a ray until it falls in (returns true) or gets far away (false).
// The photon is left at its final position.
bool falls_in(Photon& photon, double far_away);
