#include <cmath>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>

#include "check.hpp"
#include "disc.hpp"
#include "geodesic.hpp"
#include "options.hpp"
#include "png.hpp"
#include "render.hpp"

const double pi = std::acos(-1.0);

// Finds how far from the centre light can be aimed and still fall in. Aim is
// measured by angular momentum. Light goes with the spin if side is 1.
double capture_distance(double spin, double side) {
    const BlackHole hole(spin);
    const Observer observer(hole, {0, 0, 1000});
    double in = 0, out = 0.01, found = 0;
    for (int i = 0; i < 40; ++i) {
        const double angle = (in + out) / 2;
        Photon photon = observer.look({side * std::sin(angle), 0, -std::cos(angle)});
        found = side * photon.spin_momentum();
        (hole.falls_in(photon, 2000) ? in : out) = angle;
    }
    return found;
}

// Theory: without spin, light aimed closer than 3 * sqrt(3) = 5.196 falls in.
void capture_limit() {
    check_close(capture_distance(0, 1), 3 * std::sqrt(3.0), 2e-3, "capture distance");
}

// Spin helps light going the same way to escape, and traps light going against
// it. The limits come from the exact radius at which light can circle.
void spinning_capture_limit() {
    for (const double a : {0.3, 0.7, 0.95}) {
        for (const double side : {1.0, -1.0}) {
            const double r = 2 * (1 + std::cos(2.0 / 3 * std::acos(-side * a)));
            const double aim = -(r * r * r - 3 * r * r + a * a * r + a * a) / (a * (r - 1));
            check_close(side * capture_distance(a, side), aim, 3e-3,
                        "capture at spin " + std::to_string(side * a));
        }
    }
}

// Theory: light passing far away bends by 4 / b + 15 pi / (4 b^2).
void weak_bending() {
    constexpr double b = 200;
    constexpr double start = 1e6;
    const BlackHole hole(0);
    Photon photon = Observer(hole, {0, 0, start}).look(normalise({b / start, 0, -1}));
    const Vec3 before = normalise(hole.velocity(photon));
    const double aim = photon.spin_momentum();
    check(!hole.falls_in(photon, start), "light should escape");
    const Vec3 after = normalise(hole.velocity(photon));
    const double angle = std::asin(length(cross(before, after)));
    check_close(angle, 4 / aim + 15 * pi / (4 * aim * aim), 2e-5, "bending angle");
}

// Light can circle at radius 3 without spin, though not for long.
void photon_sphere() {
    const BlackHole hole(0);
    LightPaths paths(hole);
    paths.start(0, Observer(hole, {3, 0, 0}).look({0, 0, 1}));
    double travelled = 0;
    while (travelled < 5) {
        const Vec3 before = paths.photon(0).position;
        paths.advance();
        travelled += length(paths.photon(0).position - before);
        check_close(length(paths.photon(0).position), 3, 1e-4, "orbit radius");
    }
}

// Photons followed together must go exactly where they would alone, even when
// one of them is replaced on the way.
void separate_lanes() {
    const BlackHole hole(0.9);
    const Observer observer(hole, {0, 5, 40});
    const auto aimed = [&](std::size_t i) {
        return observer.look(normalise({0.04 * static_cast<double>(i) - 0.15, -0.2, -1}));
    };
    LightPaths together(hole);
    for (std::size_t lane = 0; lane < LightPaths::lanes; ++lane) {
        together.start(lane, aimed(lane));
    }
    constexpr int early = 5, late = 16;
    for (int i = 0; i < early; ++i) {
        together.advance();
    }
    together.start(2, aimed(20));
    together.stop(3);
    for (int i = early; i < late; ++i) {
        together.advance();
    }
    int crossings = 0;
    for (std::size_t lane = 0; lane < LightPaths::lanes; ++lane) {
        if (lane == 3) {
            continue;
        }
        LightPaths alone(hole);
        alone.start(0, aimed(lane == 2 ? 20 : lane));
        for (int i = lane == 2 ? early : 0; i < late; ++i) {
            alone.advance();
            if (const auto crossing = alone.disc_crossing(0)) {
                ++crossings;
                check_close(crossing->position.y, 0, 1e-4, "crossing is on the disc");
                check_close(hole.null_error(*crossing), 0, 1e-3, "crossing is still light");
            }
        }
        const Photon a = together.photon(lane);
        const Photon b = alone.photon(0);
        check(length(a.position - b.position) == 0 && length(a.momentum - b.momentum) == 0,
              "lane " + std::to_string(lane) + " is not affected by the others");
    }
    check(crossings > 0, "some should cross the disc");

    // Replacing one photon must not hide a crossing its neighbour just made.
    LightPaths pair(hole);
    pair.start(0, aimed(0));
    pair.start(1, aimed(1));
    while (!pair.disc_crossing(1)) {
        pair.advance();
    }
    const Vec3 crossing = pair.disc_crossing(1)->position;
    pair.start(0, aimed(2));
    const auto again = pair.disc_crossing(1);
    check(again && length(again->position - crossing) == 0, "neighbour keeps its crossing");
}

// Three quantities never change along a path. The third, Carter's constant, is
// special to spinning black holes and is a strict test of the equations.
void conserved_quantities() {
    const double a = 0.9;
    const BlackHole hole(a);
    const Observer observer(hole, {3, 14, 38});
    const auto carter = [a, &hole](const Photon& photon) {
        const Vec3 x = photon.position;
        const Vec3 p = photon.momentum;
        const double r = hole.radius(x);
        const double cosine = x.y / r;
        const double sine = std::sqrt(1 - cosine * cosine);
        const double polar =
            cosine / sine * (x.x * p.x + x.z * p.z) - r * sine * p.y;
        const double spin_part = photon.spin_momentum() / sine;
        return polar * polar + cosine * cosine * (spin_part * spin_part - a * a);
    };
    int escaped = 0;
    for (int i = -6; i <= 6; ++i) {
        const Vec3 direction = normalise(-Vec3{3, 14, 38} + 1.3 * i * Vec3{1, 0.4, -0.2});
        Photon photon = observer.look(direction);
        const double spin_momentum = photon.spin_momentum();
        const double constant = carter(photon);
        check_close(hole.null_error(photon), 0, 1e-12, "starts as light");
        if (!hole.falls_in(photon, 100)) {
            ++escaped;
            check_close(hole.null_error(photon), 0, 1e-4, "stays light");
            check_close(photon.spin_momentum(), spin_momentum, 1e-4, "angular momentum");
            check_close(carter(photon), constant, 2e-3, "Carter's constant");
        }
    }
    check(escaped >= 4, "enough rays should escape to be a useful test");
}

// Theory gives the exact size of the shadow for an observer at any distance.
void shadow_size() {
    const BlackHole hole(0);
    for (const double r : {4.0, 10.0, 40.0}) {
        const Observer observer(hole, {0, 0, r});
        const double edge = std::asin(3 * std::sqrt(3.0) * std::sqrt(1 - 2 / r) / r);
        for (const double side : {0.995, 1.005}) {
            const double angle = edge * side;
            Photon photon = observer.look({std::sin(angle), 0, -std::cos(angle)});
            check(hole.falls_in(photon, 200) == (side < 1),
                  "shadow edge at r = " + std::to_string(r));
        }
    }
}

void innermost_orbits() {
    check_close(innermost_orbit(0), 6, 1e-12, "no spin");
    check_close(innermost_orbit(0.9), 2.3209, 1e-4, "with the spin");
    check_close(innermost_orbit(-0.9), 8.7174, 1e-4, "against the spin");
    check_close(innermost_orbit(0.998), 1.2370, 1e-4, "fast spin");
}

// Far from the black hole, gravity is weak and Newton's formula should do.
void heat_far_away() {
    for (const double spin : {-0.9, 0.0, 0.5, 0.998}) {
        const DiscHeat heat(spin);
        const auto difference = [&](double r) {
            const double newton = (1 - std::sqrt(innermost_orbit(spin) / r)) / (r * r * r);
            return std::abs(heat.at(r) / newton - 1);
        };
        check(difference(1e4) < 0.02, "close to Newton");
        check(difference(1e6) < 0.002, "closer to Newton further away");
        check(difference(1e6) < difference(1e4), "approaches Newton");
    }
}

// The heat must account for the energy and angular momentum that gas loses as
// it drifts from one orbit to the next. This adds that up numerically, from
// formulas for circular orbits, rather than using the solution in the program.
void heat_conservation() {
    for (const double a : {-0.95, 0.0, 0.5, 0.95, 0.998}) {
        const auto rate = [a](double r) { return 1 / (std::pow(r, 1.5) + a); };
        const auto bottom = [a](double r) {
            return std::sqrt(1 - 3 / r + 2 * a / std::pow(r, 1.5));
        };
        const auto energy = [&](double r) {
            return (1 - 2 / r + a / std::pow(r, 1.5)) / bottom(r);
        };
        const auto momentum = [&](double r) {
            return std::sqrt(r) * (1 - 2 * a / std::pow(r, 1.5) + a * a / (r * r)) / bottom(r);
        };
        const auto left = [&](double r) { return energy(r) - rate(r) * momentum(r); };

        const DiscHeat heat(a);
        const double inner = innermost_orbit(a);
        check(heat.at(inner) == 0 && heat.at(0.9 * inner) == 0, "no heat inside the disc");
        for (const double r : {1.1 * inner, 1.5 * inner, 3 * inner, 10 * inner}) {
            constexpr int parts = 20000;
            const double width = (r - inner) / parts;
            double sum = 0;
            for (int i = 0; i < parts; ++i) {
                const double from = inner + i * width;
                sum += left(from + width / 2) * (momentum(from + width) - momentum(from));
            }
            const double rate_change = -1.5 * std::sqrt(r) * rate(r) * rate(r);
            const double expected = -rate_change * sum / (left(r) * left(r) * r) / 1.5;
            check_close(heat.at(r) / expected, 1, 1e-5, "heat at spin " + std::to_string(a));
            check(heat.at(r) <= heat.peak(), "nothing is above the peak");
        }
    }
}

void redshift() {
    // Light with no angular momentum is only affected by slowed clocks.
    check_close(frequency_shift({{10, 0, 0}, {0, -1, 0}}, 10, 0), std::sqrt(0.7), 1e-12,
                "seen from above");
    // Gas at (10, 0, 0) moves towards -z. A traced ray arriving there while
    // moving towards +z came from a camera on the -z side, so the gas is
    // approaching that camera and its light should arrive bluer.
    const Observer beside(BlackHole(0), {10, 0, 0});
    const double approaching = frequency_shift(beside.look({0, 0, 1}), 10, 0);
    const double receding = frequency_shift(beside.look({0, 0, -1}), 10, 0);
    // Compare with special relativity for a hovering observer beside the gas.
    const double speed = std::sqrt(1 / (10.0 - 2));
    const double doppler = std::sqrt((1 + speed) / (1 - speed));
    check_close(approaching, std::sqrt(0.8) * doppler, 1e-12, "approaching");
    check_close(receding, std::sqrt(0.8) / doppler, 1e-12, "receding");
    check_close(beside.blueshift(), 1 / std::sqrt(0.8), 1e-12, "hovering observer");
}

void blackbody_colours() {
    const Vec3 white = blackbody(6500);
    check_close(white.x, 1, 1e-9, "red at 6500 K");
    check_close(white.z, 1, 1e-9, "blue at 6500 K");
    check(blackbody(3000).x > 2 * blackbody(3000).z, "cool is red");
    check(blackbody(15000).z > blackbody(15000).x, "hot is blue");
}

// The side of the disc moving towards the camera must look brighter.
void disc_asymmetry() {
    constexpr int width = 64, height = 36;
    for (const double spin : {0.0, 0.95, -0.95}) {
        View view;
        view.spin = spin;
        const auto light = render_light(view, width, height, 1);
        double left = 0, right = 0;
        for (int row = 0; row < height; ++row) {
            for (int column = 0; column < width; ++column) {
                const double value = light[static_cast<std::size_t>(row * width + column)].y;
                check(std::isfinite(value) && value >= 0, "light must be a sensible number");
                (column < width / 2 ? left : right) += value;
            }
        }
        check(left > 2 * right, "approaching side should be brighter");
    }
}

void progress_reports() {
    constexpr int width = 32, height = 50;
    std::vector<int> reports;
    const auto watched = render_light({}, width, height, 1, [&reports](int done, int total) {
        reports.push_back(total == height ? done : -1);
    });
    check(reports.size() == height, "one report per row");
    for (int i = 0; i < height; ++i) {
        check(reports[static_cast<std::size_t>(i)] == i + 1, "reports count up in order");
    }
    const auto unwatched = render_light({}, width, height, 1);
    for (std::size_t i = 0; i < watched.size(); ++i) {
        check(length(watched[i] - unwatched[i]) == 0, "progress must not change the picture");
    }
}

void presets() {
    const View spinning = parse_options({"out.png", "--preset", "spinning"}).view;
    check(spinning.spin == 0.95 && spinning.hottest == 5500 && spinning.exposure == 14,
          "spinning preset");
    const View classic = parse_options({"out.png", "--preset", "classic"}).view;
    const View plain = parse_options({"out.png"}).view;
    check(classic.spin == plain.spin && classic.hottest == plain.hottest &&
              classic.exposure == plain.exposure,
          "classic preset is the default look");

    // The user's own choice wins, whichever comes first.
    const View before = parse_options({"--spin", "0.5", "--preset", "spinning", "out.png"}).view;
    const View after = parse_options({"--preset", "spinning", "--spin", "0.5", "out.png"}).view;
    check(before.spin == 0.5 && before.hottest == 5500, "option before preset");
    check(after.spin == 0.5 && after.hottest == 5500, "option after preset");
}

void option_errors() {
    const std::vector<std::vector<std::string>> mistakes{
        {},
        {"out.png", "--preset", "purple"},
        {"out.png", "--preset"},
        {"out.png", "--spin", "1"},
        {"out.png", "--spin", "fast"},
        {"out.png", "--spin", "0.5x"},
        {"out.png", "--width", "100.5"},
        {"out.png", "--colour", "red"},
        {"out.png", "second.png"}};
    for (const auto& words : mistakes) {
        bool refused = false;
        try {
            parse_options(words);
        } catch (const std::invalid_argument&) {
            refused = true;
        }
        check(refused, "should be refused: " + (words.empty() ? "nothing" : words.back()));
    }
}

void png_format() {
    const auto png = encode_png({1, 1, {255, 0, 0}});
    const std::vector<std::uint8_t> end{0, 0, 0, 0, 'I', 'E', 'N', 'D', 0xAE, 0x42, 0x60, 0x82};
    check(std::vector<std::uint8_t>(png.end() - 12, png.end()) == end, "last chunk and checksum");
}

int main(int argc, char** argv) {
    return run_test(argc, argv,
                    {{"capture_limit", capture_limit},
                     {"spinning_capture_limit", spinning_capture_limit},
                     {"conserved_quantities", conserved_quantities},
                     {"innermost_orbits", innermost_orbits},
                     {"weak_bending", weak_bending},
                     {"photon_sphere", photon_sphere},
                     {"separate_lanes", separate_lanes},
                     {"shadow_size", shadow_size},
                     {"heat_far_away", heat_far_away},
                     {"heat_conservation", heat_conservation},
                     {"redshift", redshift},
                     {"blackbody", blackbody_colours},
                     {"disc_asymmetry", disc_asymmetry},
                     {"progress_reports", progress_reports},
                     {"presets", presets},
                     {"option_errors", option_errors},
                     {"png_format", png_format}});
}
