#include "render.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstddef>
#include <mutex>
#include <thread>

#include "disc.hpp"
#include "geodesic.hpp"
#include "sky.hpp"

namespace {

const double radians = std::acos(-1.0) / 180;

// Runs work(i) for every i below count, shared between all CPU cores.
template <typename Work>
void in_parallel(int count, const Work& work) {
    std::atomic<int> next{0};
    std::vector<std::thread> threads(std::max(1u, std::thread::hardware_concurrency()));
    for (auto& thread : threads) {
        thread = std::thread([&] {
            for (int i = next++; i < count; i = next++) {
                work(i);
            }
        });
    }
    for (auto& thread : threads) {
        thread.join();
    }
}

// Follows rays back from the camera. Running time backwards turns the black
// hole the other way, so the rays are traced around one with opposite spin.
class Tracer {
public:
    Tracer(const View& view, Vec3 camera)
        : backwards_hole_(-view.spin),
          observer_(backwards_hole_, camera),
          disc_(view.spin, view.hottest, view.exposure, view.thickness),
          far_away_(50 * length(camera)),
          time_(view.time),
          gas_step_(view.gas_step) {}

    // Finds the light arriving from each of `count` directions. Calls
    // direction_of(i) for each one, and later result(i, light), in any order.
    template <typename DirectionOf, typename Result>
    void trace(int count, const DirectionOf& direction_of, const Result& result) const {
        struct Ray {
            int index = -1;  // -1 if there is nothing left for this lane to do
            Vec3 light;
            double visible = 1;  // share of light not yet blocked by gas in front
        };
        LightPaths paths(backwards_hole_);
        std::array<Ray, LightPaths::lanes> rays;
        int next = 0;
        int unfinished = count;
        const auto start_next = [&](std::size_t lane) {
            rays[lane] = Ray{};
            if (next < count) {
                rays[lane].index = next;
                paths.start(lane, observer_.look(direction_of(next++)));
            } else {
                paths.stop(lane);
            }
        };
        for (std::size_t lane = 0; lane < rays.size(); ++lane) {
            start_next(lane);
        }
        while (unfinished > 0) {
            paths.advance();
            for (std::size_t lane = 0; lane < rays.size(); ++lane) {
                if (rays[lane].index >= 0 && finished(paths, lane, rays[lane].light,
                                                      rays[lane].visible)) {
                    result(rays[lane].index, rays[lane].light);
                    --unfinished;
                    start_next(lane);
                }
            }
        }
    }

private:
    // Adds up the light along the part of the last step that is in the gas.
    void pass_through_gas(const LightPaths& paths, std::size_t lane, Vec3& light,
                          double& visible) const {
        const double size = paths.step_size(lane);
        if (size == 0) {
            return;
        }
        const double spin_momentum = paths.photon(lane).spin_momentum();
        const double speed = length(paths.velocity(lane));
        double share = 0;
        while (share < 1 && visible > 0.01) {
            const Vec3 position = paths.along_step(lane, share);
            const double r = backwards_hole_.radius(position);
            const double gap = disc_.gap(position, r);
            const double piece =
                std::min(std::max(gap, gas_step_ * disc_.detail(r)) / (speed * size), 1 - share);
            if (gap == 0) {
                const Vec3 middle = paths.along_step(lane, share + piece / 2);
                const Gas gas = disc_.gas_at(middle, backwards_hole_.radius(middle), spin_momentum,
                                             observer_.blueshift(), time_);
                const double passes = std::exp(-gas.fog * piece * size);
                light = light + (visible * (1 - passes)) * gas.light;
                visible *= passes;
            }
            share += piece;
        }
    }

    // Adds the light met during the last step. Returns true if that was the
    // last of it.
    bool finished(const LightPaths& paths, std::size_t lane, Vec3& light, double& visible) const {
        if (!disc_.flat()) {
            pass_through_gas(paths, lane, light, visible);
        } else if (const auto crossing = paths.disc_crossing(lane)) {
            const Glow glow = disc_.glow(*crossing, backwards_hole_.radius(crossing->position),
                                         observer_.blueshift(), time_);
            light = light + visible * glow.light;
            visible *= 1 - glow.opacity;
        }
        const Photon photon = paths.photon(lane);
        if (visible <= 0.01 || backwards_hole_.swallowed(photon)) {
            return true;
        }
        const Vec3 velocity = paths.velocity(lane);
        if (length(photon.position) > far_away_ && dot(photon.position, velocity) > 0) {
            light = light + visible * sky(normalise(velocity));
            return true;
        }
        return false;
    }

    BlackHole backwards_hole_;
    Observer observer_;
    Disc disc_;
    double far_away_;
    double time_;
    double gas_step_;
};

// Blurs by averaging along rows, then columns, with bell-curve weights.
void blur(std::vector<Vec3>& image, int width, int height, double radius) {
    const int reach = static_cast<int>(std::ceil(2.5 * radius));
    std::vector<double> weights(static_cast<std::size_t>(reach) + 1);
    double total = 0;
    for (int i = 0; i <= reach; ++i) {
        weights[static_cast<std::size_t>(i)] = std::exp(-0.5 * i * i / (radius * radius));
        total += (i == 0 ? 1 : 2) * weights[static_cast<std::size_t>(i)];
    }
    const auto pass = [&](int lines, int count, int line_step, int item_step) {
        const std::vector<Vec3> source = image;
        in_parallel(lines, [&](int line) {
            for (int i = 0; i < count; ++i) {
                Vec3 sum;
                for (int offset = -reach; offset <= reach; ++offset) {
                    const int from = std::clamp(i + offset, 0, count - 1);
                    const double weight = weights[static_cast<std::size_t>(std::abs(offset))];
                    sum = sum + weight * source[static_cast<std::size_t>(line * line_step +
                                                                         from * item_step)];
                }
                image[static_cast<std::size_t>(line * line_step + i * item_step)] =
                    (1 / total) * sum;
            }
        });
    };
    pass(height, width, width, 1);
    pass(width, height, 1, width);
}

// How much stronger to make the colours. 1 leaves them as they are.
constexpr double colour_boost = 2.6;

// Squeezes any brightness into the range 0 to 1, as film does, then allows for
// how screens display brightness.
double to_screen(double light) { return std::pow(1 - std::exp(-light), 1 / 2.2); }

std::uint8_t to_byte(double value) {
    return static_cast<std::uint8_t>(255 * std::clamp(value, 0.0, 1.0) + 0.5);
}

}  // namespace

std::vector<Vec3> render_light(const View& view, int width, int height, int samples,
                               const Progress& progress) {
    const double up_angle = view.degrees_above * radians;
    const Vec3 position{0, view.distance * std::sin(up_angle), view.distance * std::cos(up_angle)};
    const Vec3 forward = normalise(-position);
    const Vec3 level = normalise(cross(forward, {0, 1, 0}));
    const Vec3 upright = cross(level, forward);
    const double roll = view.roll_degrees * radians;
    const Vec3 right = std::cos(roll) * level + std::sin(roll) * upright;
    const Vec3 up = std::cos(roll) * upright - std::sin(roll) * level;
    const double pixel = 2 * std::tan(view.degrees_wide * radians / 2) / width;
    const Tracer tracer(view, position);

    std::vector<Vec3> image(static_cast<std::size_t>(width) * static_cast<std::size_t>(height));
    std::mutex progress_lock;
    int rows_done = 0;
    in_parallel(height, [&](int row) {
        const int per_pixel = samples * samples;
        Vec3* const pixels =
            &image[static_cast<std::size_t>(row) * static_cast<std::size_t>(width)];
        tracer.trace(
            width * per_pixel,
            [&](int ray) {
                const int column = ray / per_pixel;
                const int i = ray % per_pixel;
                const double x = column + (i % samples + 0.5) / samples - width / 2.0;
                const double y = height / 2.0 - row - (i / samples + 0.5) / samples;
                return normalise(forward + pixel * x * right + pixel * y * up);
            },
            [&](int ray, Vec3 light) {
                pixels[ray / per_pixel] = pixels[ray / per_pixel] + (1.0 / per_pixel) * light;
            });
        if (progress) {
            const std::lock_guard<std::mutex> only_one_thread(progress_lock);
            progress(++rows_done, height);
        }
    });
    return image;
}

Image develop(std::vector<Vec3> light, int width, int height) {
    std::vector<Vec3> narrow = light;
    std::vector<Vec3> wide = light;
    blur(narrow, width, height, width / 250.0);
    blur(wide, width, height, width / 40.0);
    Image image{width, height, {}};
    for (std::size_t i = 0; i < light.size(); ++i) {
        const Vec3 total = 1.5 * (0.8 * light[i] + 0.16 * narrow[i] + 0.1 * wide[i]);
        const Vec3 screen{to_screen(total.x), to_screen(total.y), to_screen(total.z)};
        const double grey = 0.3 * screen.x + 0.59 * screen.y + 0.11 * screen.z;
        for (const double channel : {screen.x, screen.y, screen.z}) {
            image.pixels.push_back(to_byte(grey + colour_boost * (channel - grey)));
        }
    }
    return image;
}
