#include "geodesic.hpp"

namespace {

// In these coordinates the exact paths of light obey an equation that looks
// like Newton's: acceleration = -3 h^2 position / r^5, where h is the angular
// momentum. It is constant along a path because the pull is always central.
Vec3 acceleration(Vec3 position, double h_squared) {
    const double r_squared = dot(position, position);
    const double r = std::sqrt(r_squared);
    return (-3 * h_squared / (r_squared * r_squared * r)) * position;
}

}  // namespace

Photon launch(Vec3 position, Vec3 direction) {
    const double r = length(position);
    const Vec3 outward = (1 / r) * position;
    const double radial = dot(direction, outward);
    const Vec3 sideways = direction - radial * outward;
    // Space is stretched radially near the black hole, so what the observer
    // sees as the direction has to be converted to these coordinates.
    return {position, radial * outward + (1 / std::sqrt(1 - horizon / r)) * sideways};
}

Photon step(const Photon& photon, double size) {
    const Vec3 momentum = cross(photon.position, photon.velocity);
    const double h_squared = dot(momentum, momentum);
    const auto slope = [h_squared](const Photon& p) {
        return Photon{p.velocity, acceleration(p.position, h_squared)};
    };
    const auto moved = [&photon](const Photon& k, double by) {
        return Photon{photon.position + by * k.position, photon.velocity + by * k.velocity};
    };
    const Photon k1 = slope(photon);
    const Photon k2 = slope(moved(k1, size / 2));
    const Photon k3 = slope(moved(k2, size / 2));
    const Photon k4 = slope(moved(k3, size));
    const auto blend = [size](Vec3 a, Vec3 b, Vec3 c, Vec3 d) {
        return (size / 6) * (a + 2 * b + 2 * c + d);
    };
    return {photon.position + blend(k1.position, k2.position, k3.position, k4.position),
            photon.velocity + blend(k1.velocity, k2.velocity, k3.velocity, k4.velocity)};
}

double step_size(const Photon& photon) {
    return 0.06 * length(photon.position) / length(photon.velocity);
}

bool falls_in(Photon& photon, double far_away) {
    while (true) {
        const double r = length(photon.position);
        if (r < horizon * 1.001) {
            return true;
        }
        if (r > far_away && dot(photon.position, photon.velocity) > 0) {
            return false;
        }
        photon = step(photon, step_size(photon));
    }
}
