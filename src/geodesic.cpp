#include "geodesic.hpp"

#include <algorithm>
#include <cstddef>
#include <stdexcept>

namespace {

// The Kerr metric can be written as flat space plus one extra term,
//     g = flat + strength * l * l,
// where l is a light ray heading inwards with time part 1 and space part
// `inward`. Everything needed at one point is worked out here.
struct Field {
    double r;
    double strength;
    Vec3 inward;
};

double kerr_radius(Vec3 p, double a) {
    const double b = dot(p, p) - a * a;
    return std::sqrt((b + std::sqrt(b * b + 4 * a * a * p.y * p.y)) / 2);
}

Field field_at(Vec3 p, double a) {
    const double r = kerr_radius(p, a);
    const double size = r * r + a * a;
    return {r, 2 * r * r * r / (r * r * r * r + a * a * p.y * p.y),
            {(r * p.x - a * p.z) / size, p.y / r, (r * p.z + a * p.x) / size}};
}

struct Slope {
    Vec3 position;
    Vec3 momentum;
};

// Hamilton's equations for H = (p^2 - 1 - strength * s^2) / 2, where
// s = 1 + inward . p. Paths of light are the ones with H = 0.
Slope slope_at(const Photon& photon, double a) {
    // This runs billions of times per picture, so shared parts are worked out
    // once and divisions, which are slow, are kept to a minimum.
    const Vec3 x = photon.position;
    const Vec3 p = photon.momentum;
    const double a2 = a * a;
    const double y2 = x.y * x.y;
    const double b = dot(x, x) - a2;
    const double root = std::sqrt(b * b + 4 * a2 * y2);
    const double r2 = (b + root) / 2;
    const double r = std::sqrt(r2);
    const double inverse_r = 1 / r;
    const double inverse_size = 1 / (r2 + a2);
    const double inverse_bottom = 1 / (r2 * r2 + a2 * y2);

    const double strength = 2 * r2 * r * inverse_bottom;
    const Vec3 inward{(r * x.x - a * x.z) * inverse_size, x.y * inverse_r,
                      (r * x.z + a * x.x) * inverse_size};
    const double s = 1 + dot(inward, p);

    // The bottom of this fraction, 2 r^2 - |x|^2 + a^2, is equal to `root`,
    // and r^2 * root is equal to r^4 + a^2 y^2.
    const double scale = r * inverse_bottom;
    const Vec3 grad_r{scale * r2 * x.x, scale * (r2 + a2) * x.y, scale * r2 * x.z};

    // Each gradient is a multiple of grad_r plus a part along the spin axis.
    const double strength_r = strength * (3 * inverse_r - 4 * r2 * r * inverse_bottom);
    const double strength_y = -strength * 2 * a2 * x.y * inverse_bottom;

    // The gradient of s, treating p as fixed.
    const double across = x.x * p.x + x.z * p.z;
    const double top = r * across + a * (x.x * p.z - x.z * p.x);
    const double s_r = (across - 2 * r * top * inverse_size) * inverse_size -
                       x.y * p.y * inverse_r * inverse_r;
    const Vec3 s_direct{(r * p.x + a * p.z) * inverse_size, p.y * inverse_r,
                        (r * p.z - a * p.x) * inverse_size};

    const double fs = strength * s;
    const double half_s2 = s * s / 2;
    return {p - fs * inward, (half_s2 * strength_r + fs * s_r) * grad_r + fs * s_direct +
                                 Vec3{0, half_s2 * strength_y, 0}};
}

}  // namespace

BlackHole::BlackHole(double spin) : spin_(spin) {
    if (!(std::abs(spin) < 1)) {
        throw std::invalid_argument("spin must be between -1 and 1");
    }
}

double BlackHole::horizon() const { return 1 + std::sqrt(1 - spin_ * spin_); }

double BlackHole::radius(Vec3 position) const { return kerr_radius(position, spin_); }

Vec3 BlackHole::velocity(const Photon& photon) const {
    const Field field = field_at(photon.position, spin_);
    const double s = 1 + dot(field.inward, photon.momentum);
    return photon.momentum - (field.strength * s) * field.inward;
}

double BlackHole::null_error(const Photon& photon) const {
    const Field field = field_at(photon.position, spin_);
    const double s = 1 + dot(field.inward, photon.momentum);
    return dot(photon.momentum, photon.momentum) - 1 - field.strength * s * s;
}

Photon BlackHole::step(const Photon& photon, double size) const {
    const auto moved = [&photon](const Slope& k, double by) {
        return Photon{photon.position + by * k.position, photon.momentum + by * k.momentum};
    };
    const Slope k1 = slope_at(photon, spin_);
    const Slope k2 = slope_at(moved(k1, size / 2), spin_);
    const Slope k3 = slope_at(moved(k2, size / 2), spin_);
    const Slope k4 = slope_at(moved(k3, size), spin_);
    const auto blend = [size](Vec3 a, Vec3 b, Vec3 c, Vec3 d) {
        return (size / 6) * (a + 2 * b + 2 * c + d);
    };
    return {photon.position + blend(k1.position, k2.position, k3.position, k4.position),
            photon.momentum + blend(k1.momentum, k2.momentum, k3.momentum, k4.momentum)};
}

double BlackHole::step_size(const Photon& photon) const {
    // Momentum grows large for light that lingers just outside the horizon.
    const Field field = field_at(photon.position, spin_);
    const double s = 1 + dot(field.inward, photon.momentum);
    const Vec3 velocity = photon.momentum - (field.strength * s) * field.inward;
    const double speed_squared =
        std::max(dot(velocity, velocity), dot(photon.momentum, photon.momentum));
    return 0.09 * field.r / std::sqrt(speed_squared);
}

bool BlackHole::swallowed(const Photon& photon) const {
    // The first check is quick and rules out nearly every point.
    const Vec3 x = photon.position;
    return dot(x, x) < 6 && radius(x) < horizon() * 1.001;
}

bool BlackHole::falls_in(Photon& photon, double far_away) const {
    while (true) {
        if (swallowed(photon)) {
            return true;
        }
        if (length(photon.position) > far_away && dot(photon.position, velocity(photon)) > 0) {
            return false;
        }
        photon = step(photon, step_size(photon));
    }
}

Observer::Observer(const BlackHole& hole, Vec3 position) : position_(position) {
    const Field field = field_at(position, hole.spin());
    if (hole.radius(position) <= hole.horizon() || field.strength >= 1) {
        throw std::invalid_argument("nothing can hover this close to the black hole");
    }

    // A direction in space and time, with the metric's way of multiplying them.
    struct Four {
        double t;
        Vec3 space;
    };
    const auto along_l = [&field](const Four& v) { return v.t + dot(field.inward, v.space); };
    const auto product = [&](const Four& v, const Four& w) {
        return -v.t * w.t + dot(v.space, w.space) + field.strength * along_l(v) * along_l(w);
    };

    const Four rest{1 / std::sqrt(1 - field.strength), {0, 0, 0}};
    axes_[0] = normalise(position);
    const Vec3 helper = std::abs(axes_[0].y) < 0.9 ? Vec3{0, 1, 0} : Vec3{1, 0, 0};
    axes_[1] = normalise(cross(helper, axes_[0]));
    axes_[2] = cross(axes_[0], axes_[1]);

    // Turn those axes into three directions that are at right angles to each
    // other, and have length 1, according to this observer (Gram-Schmidt).
    Four frame[3];
    for (std::size_t i = 0; i < 3; ++i) {
        Four v{0, axes_[i]};
        const double with_rest = product(v, rest);
        v = {v.t + with_rest * rest.t, v.space + with_rest * rest.space};
        for (std::size_t j = 0; j < i; ++j) {
            const double overlap = product(v, frame[j]);
            v = {v.t - overlap * frame[j].t, v.space - overlap * frame[j].space};
        }
        const double size = std::sqrt(product(v, v));
        frame[i] = {v.t / size, (1 / size) * v.space};
    }

    // Convert to momentum form: lower the index, and note the energy.
    const auto momentum = [&](const Four& v) {
        return v.space + (field.strength * along_l(v)) * field.inward;
    };
    const auto energy = [&](const Four& v) { return v.t - field.strength * along_l(v); };
    rest_momentum_ = momentum(rest);
    blueshift_ = 1 / energy(rest);
    for (std::size_t i = 0; i < 3; ++i) {
        momenta_[i] = momentum(frame[i]);
        energies_[i] = energy(frame[i]);
    }
}

Photon Observer::look(Vec3 direction) const {
    Vec3 momentum = rest_momentum_;
    double energy = 1 / blueshift_;
    for (std::size_t i = 0; i < 3; ++i) {
        const double part = dot(direction, axes_[i]);
        momentum = momentum + part * momenta_[i];
        energy += part * energies_[i];
    }
    return {position_, (1 / energy) * momentum};
}
