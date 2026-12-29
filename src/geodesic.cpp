#include "geodesic.hpp"

#include <cmath>
#include <stdexcept>

namespace {

// Largest error allowed in one step, as a share of the size of the numbers.
constexpr double tolerance = 1e-6;

// Longest step allowed, as a share of the distance from the centre. Without a
// limit, a step could pass through the disc and back without being noticed.
constexpr double longest_step = 0.5;

// Light heading outwards beyond this distance meets nothing else, so the limit
// above no longer applies.
constexpr double open_space = 30;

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

// A photon's position and momentum, or how fast they are changing. Vector is
// Vec3 for one photon, or LaneVec3 for several at once.
template <typename Vector>
struct State {
    Vector position;
    Vector momentum;
};

template <typename Vector>
State<Vector> operator+(const State<Vector>& a, const State<Vector>& b) {
    return {a.position + b.position, a.momentum + b.momentum};
}
template <typename Vector>
State<Vector> operator-(const State<Vector>& a, const State<Vector>& b) {
    return {a.position - b.position, a.momentum - b.momentum};
}
template <typename Vector>
State<Vector> operator*(const decltype(Vector::x)& s, const State<Vector>& a) {
    return {s * a.position, s * a.momentum};
}

// Hamilton's equations for H = (p^2 - 1 - strength * s^2) / 2, where
// s = 1 + inward . p. Paths of light are the ones with H = 0.
template <typename Vector>
State<Vector> slope_at(const State<Vector>& photon, double a) {
    using std::sqrt;
    using Number = decltype(Vector::x);
    // This runs billions of times per picture, so shared parts are worked out
    // once and divisions, which are slow, are kept to a minimum.
    const Vector x = photon.position;
    const Vector p = photon.momentum;
    const double a2 = a * a;
    const Number y2 = x.y * x.y;
    const Number b = dot(x, x) - a2;
    const Number root = sqrt(b * b + 4 * a2 * y2);
    const Number r2 = (b + root) / 2;
    const Number r = sqrt(r2);
    const Number inverse_r = 1 / r;
    const Number inverse_size = 1 / (r2 + a2);
    const Number inverse_bottom = 1 / (r2 * r2 + a2 * y2);

    const Number strength = 2 * r2 * r * inverse_bottom;
    const Vector inward{(r * x.x - a * x.z) * inverse_size, x.y * inverse_r,
                      (r * x.z + a * x.x) * inverse_size};
    const Number s = 1 + dot(inward, p);

    // The bottom of this fraction, 2 r^2 - |x|^2 + a^2, is equal to `root`,
    // and r^2 * root is equal to r^4 + a^2 y^2.
    const Number scale = r * inverse_bottom;
    const Vector grad_r{scale * r2 * x.x, scale * (r2 + a2) * x.y, scale * r2 * x.z};

    // Each gradient is a multiple of grad_r plus a part along the spin axis.
    const Number strength_r = strength * (3 * inverse_r - 4 * r2 * r * inverse_bottom);
    const Number strength_y = -strength * 2 * a2 * x.y * inverse_bottom;

    // The gradient of s, treating p as fixed.
    const Number across = x.x * p.x + x.z * p.z;
    const Number top = r * across + a * (x.x * p.z - x.z * p.x);
    const Number s_r = (across - 2 * r * top * inverse_size) * inverse_size -
                       x.y * p.y * inverse_r * inverse_r;
    const Vector s_direct{(r * p.x + a * p.z) * inverse_size, p.y * inverse_r,
                        (r * p.z - a * p.x) * inverse_size};

    const Number fs = strength * s;
    const Number half_s2 = s * s / 2;
    return {p - fs * inward, (half_s2 * strength_r + fs * s_r) * grad_r + fs * s_direct +
                                 Vector{0, half_s2 * strength_y, 0}};
}

template <typename Vector>
struct Step {
    State<Vector> end;
    State<Vector> end_slope;
    State<Vector> error;  // an estimate
    Vector bend;          // for finding points between the start and the end
};

// One step of the Dormand-Prince method. It combines slopes at several points
// to get a fifth-order answer. Combining them another way gives a slightly
// different answer, and the difference is an estimate of the error.
template <typename Vector>
Step<Vector> dormand_prince(const State<Vector>& start, const State<Vector>& k1,
                            const decltype(Vector::x)& h, double spin) {
    const auto k2 = slope_at(start + h * ((1.0 / 5) * k1), spin);
    const auto k3 = slope_at(start + h * ((3.0 / 40) * k1 + (9.0 / 40) * k2), spin);
    const auto k4 = slope_at(
        start + h * ((44.0 / 45) * k1 - (56.0 / 15) * k2 + (32.0 / 9) * k3), spin);
    const auto k5 = slope_at(start + h * ((19372.0 / 6561) * k1 - (25360.0 / 2187) * k2 +
                                          (64448.0 / 6561) * k3 - (212.0 / 729) * k4),
                             spin);
    const auto k6 = slope_at(start + h * ((9017.0 / 3168) * k1 - (355.0 / 33) * k2 +
                                          (46732.0 / 5247) * k3 + (49.0 / 176) * k4 -
                                          (5103.0 / 18656) * k5),
                             spin);
    const auto end = start + h * ((35.0 / 384) * k1 + (500.0 / 1113) * k3 + (125.0 / 192) * k4 -
                                  (2187.0 / 6784) * k5 + (11.0 / 84) * k6);
    const auto k7 = slope_at(end, spin);
    return {end, k7,
            h * ((71.0 / 57600) * k1 - (71.0 / 16695) * k3 + (71.0 / 1920) * k4 -
                 (17253.0 / 339200) * k5 + (22.0 / 525) * k6 - (1.0 / 40) * k7),
            h * ((-12715105075.0 / 11282082432) * k1.position +
                 (87487479700.0 / 32700410799) * k3.position -
                 (10690763975.0 / 1880347072) * k4.position +
                 (701980252875.0 / 199316789632) * k5.position -
                 (1453857185.0 / 822651844) * k6.position +
                 (69997945.0 / 29380423) * k7.position)};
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

bool BlackHole::swallowed(const Photon& photon) const {
    // The first check is quick and rules out nearly every point.
    const Vec3 x = photon.position;
    return dot(x, x) < 6 && radius(x) < horizon() * 1.001;
}

bool BlackHole::falls_in(Photon& photon, double far_away) const {
    LightPaths paths(*this);
    paths.start(0, photon);
    while (true) {
        photon = paths.photon(0);
        if (swallowed(photon)) {
            return true;
        }
        if (length(photon.position) > far_away && dot(photon.position, paths.velocity(0)) > 0) {
            return false;
        }
        paths.advance();
    }
}

LightPaths::LightPaths(const BlackHole& hole) : spin_(hole.spin()) {
    for (std::size_t lane = 0; lane < lanes; ++lane) {
        stop(lane);
    }
}

void LightPaths::start(std::size_t lane, const Photon& photon) {
    const auto slope = slope_at(::State<Vec3>{photon.position, photon.momentum}, spin_);
    now_.position.set(lane, photon.position);
    now_.momentum.set(lane, photon.momentum);
    slope_.position.set(lane, slope.position);
    slope_.momentum.set(lane, slope.momentum);
    // No step yet, so no crossing. Other lanes may still be asked about theirs.
    before_.position.set(lane, photon.position);
    before_.momentum.set(lane, photon.momentum);
    size_.v[lane] = 0;
    next_size_.v[lane] = longest_step * length(photon.position) / length(slope.position);
}

void LightPaths::stop(std::size_t lane) {
    start(lane, {{0, 0, 1000}, {0, 0, 1}});  // anywhere safe will do
    next_size_.v[lane] = 0;
}

Photon LightPaths::photon(std::size_t lane) const {
    return {now_.position.get(lane), now_.momentum.get(lane)};
}

void LightPaths::advance() {
    const Lanes h = next_size_;
    const auto step = dormand_prince<LaneVec3>({now_.position, now_.momentum},
                                               {slope_.position, slope_.momentum}, h, spin_);
    const Lanes error = length(step.error.position) / length(now_.position) +
                        length(step.error.momentum) / length(now_.momentum);

    before_ = now_;
    slope_before_ = slope_;
    const auto if_accepted = [&](const auto& yes, const auto& no) {
        return if_at_most(error, tolerance, yes, no);
    };
    bend_ = step.bend;
    size_ = if_accepted(h, Lanes(0));
    now_ = {if_accepted(step.end.position, now_.position),
            if_accepted(step.end.momentum, now_.momentum)};
    slope_ = {if_accepted(step.end_slope.position, slope_.position),
              if_accepted(step.end_slope.momentum, slope_.momentum)};

    // The error grows as the fifth power of the step, so the ideal change is
    // the fifth root of `room`. The power 3/16 is close to that and only needs
    // square roots. Aim a little low to avoid retries.
    const Lanes room = tolerance / (error + 1e-30);
    const Lanes eighth = sqrt(sqrt(sqrt(room)));
    const Lanes change = 0.9 * eighth * sqrt(eighth);
    // A step can overshoot into the centre, where the error is not a number.
    // The order of these checks makes the step shorter in that case.
    const Lanes capped = if_at_most(change, 4, change, 4);
    const Lanes wanted = h * if_accepted(capped, if_at_most(0.2, change, capped, 0.2));

    const Lanes distance = length(now_.position);
    const Lanes limit = longest_step * distance / length(slope_.position);
    const Lanes limited = if_at_most(wanted, limit, wanted, limit);
    const Lanes outwards = dot(now_.position, slope_.position);
    next_size_ = if_at_most(distance, open_space, limited,
                            if_at_most(outwards, 0, limited, wanted));
}

Vec3 LightPaths::along_step(std::size_t lane, double share) const {
    // A fourth-order curve that the Dormand-Prince method provides.
    const double h = size_.v[lane];
    const Vec3 start = before_.position.get(lane);
    const Vec3 change = now_.position.get(lane) - start;
    const Vec3 first = h * slope_before_.position.get(lane) - change;
    const Vec3 last = change - h * slope_.position.get(lane) - first;
    const double rest = 1 - share;
    return start + share * (change + rest * (first + share * (last + rest * bend_.get(lane))));
}

std::optional<Photon> LightPaths::disc_crossing(std::size_t lane) const {
    const double start = before_.position.y.v[lane];
    const double end = now_.position.y.v[lane];
    const bool started_above = start > 0;
    if ((end > 0) == started_above) {
        return std::nullopt;
    }
    // Estimate where the crossing is from a cubic curve that matches the
    // heights and slopes at both ends, by repeatedly halving the range.
    const double whole = size_.v[lane];
    const double start_slope = whole * slope_before_.position.y.v[lane];
    const double end_slope = whole * slope_.position.y.v[lane];
    double low = 0, high = 1;
    for (int i = 0; i < 30; ++i) {
        const double t = (low + high) / 2;
        const double u = 1 - t;
        const double height = u * u * ((1 + 2 * t) * start + t * start_slope) +
                              t * t * ((1 + 2 * u) * end - u * end_slope);
        ((height > 0) == started_above ? low : high) = t;
    }
    // Take a proper step to that point, which is more accurate than reading it
    // off the curve, and correct for the height that is left.
    const ::State<Vec3> from{before_.position.get(lane), before_.momentum.get(lane)};
    const ::State<Vec3> slope{slope_before_.position.get(lane), slope_before_.momentum.get(lane)};
    double size = low * whole;
    auto step = dormand_prince(from, slope, size, spin_);
    const double left = step.end.position.y;
    size -= left / step.end_slope.position.y;
    if (std::abs(left) > 1e-6 * length(step.end.position) && size > 0 && size < whole) {
        step = dormand_prince(from, slope, size, spin_);
    }
    return Photon{step.end.position, step.end.momentum};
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
