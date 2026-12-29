#include "render.hpp"

#include <algorithm>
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
          disc_(view.spin, view.hottest, view.exposure),
          far_away_(4 * length(camera)),
          time_(view.time) {}

    Vec3 light_from(Vec3 direction) const {
        Photon photon = observer_.look(direction);
        Vec3 light;
        double visible = 1;  // share of light not yet blocked by gas in front
        while (visible > 0.01 && !backwards_hole_.swallowed(photon)) {
            if (length(photon.position) > far_away_) {
                const Vec3 velocity = backwards_hole_.velocity(photon);
                if (dot(photon.position, velocity) > 0) {
                    return light + visible * sky(normalise(velocity));
                }
            }
            const double size = backwards_hole_.step_size(photon);
            const Photon next = backwards_hole_.step(photon, size);
            if ((photon.position.y > 0) != (next.position.y > 0)) {
                // Step again, stopping where the ray meets the disc.
                const double part =
                    photon.position.y / (photon.position.y - next.position.y);
                const Photon crossing = backwards_hole_.step(photon, part * size);
                const Glow glow = disc_.glow(crossing, backwards_hole_.radius(crossing.position),
                                             observer_.blueshift(), time_);
                light = light + visible * glow.light;
                visible *= 1 - glow.opacity;
            }
            photon = next;
        }
        return light;
    }

private:
    BlackHole backwards_hole_;
    Observer observer_;
    Disc disc_;
    double far_away_;
    double time_;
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
        for (int column = 0; column < width; ++column) {
            Vec3 total;
            for (int i = 0; i < samples * samples; ++i) {
                const double x = column + (i % samples + 0.5) / samples - width / 2.0;
                const double y = height / 2.0 - row - (i / samples + 0.5) / samples;
                const Vec3 direction = normalise(forward + pixel * x * right + pixel * y * up);
                total = total + tracer.light_from(direction);
            }
            image[static_cast<std::size_t>(row) * static_cast<std::size_t>(width) +
                  static_cast<std::size_t>(column)] = (1.0 / (samples * samples)) * total;
        }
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
