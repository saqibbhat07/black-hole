// Measures rendering speed on fixed scenes. Run it before and after a change,
// on the same computer with nothing else busy, to see whether it helped.

#include <algorithm>
#include <chrono>
#include <cstdio>

#include "render.hpp"

int main() {
    constexpr int width = 480, height = 270, samples = 2, repeats = 5;
    constexpr double rays = 1.0 * width * height * samples * samples;
    struct Scene {
        const char* name;
        double spin, thickness;
    };
    std::puts("scene              million rays per second (best of 5)");
    for (const Scene& scene : {Scene{"flat, no spin", 0, 0}, Scene{"flat, spin 0.95", 0.95, 0},
                               Scene{"thick, no spin", 0, 0.01},
                               Scene{"thick, spin 0.95", 0.95, 0.01}}) {
        View view;
        view.spin = scene.spin;
        view.thickness = scene.thickness;
        double best = 1e300;
        for (int i = 0; i < repeats; ++i) {
            const auto start = std::chrono::steady_clock::now();
            render_light(view, width, height, samples);
            const std::chrono::duration<double> taken = std::chrono::steady_clock::now() - start;
            best = std::min(best, taken.count());
        }
        std::printf("%-18s %.3f\n", scene.name, rays / best / 1e6);
    }
}
