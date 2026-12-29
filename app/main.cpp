#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>

#include "disc.hpp"
#include "png.hpp"
#include "render.hpp"

namespace {

void save(const std::string& filename, const View& view, int width, int height, int samples) {
    const auto png = encode_png(develop(render_light(view, width, height, samples), width, height));
    std::ofstream out(filename, std::ios::binary);
    out.write(reinterpret_cast<const char*>(png.data()), static_cast<std::streamsize>(png.size()));
    out.close();
    if (!out) {
        throw std::runtime_error("could not write " + filename);
    }
}

}  // namespace

int main(int argc, char** argv) {
    const std::string mode = argc > 2 ? argv[1] : "";
    try {
        if (mode == "still" && argc <= 4) {
            View view;
            view.degrees_above = argc == 4 ? std::atof(argv[3]) : 8;
            view.roll_degrees = 10;
            save(argv[2], view, 1920, 1080, 3);
            return 0;
        }
        if (mode == "frames" && argc == 4 && std::atoi(argv[3]) > 0) {
            const int count = std::atoi(argv[3]);
            for (int i = 0; i < count; ++i) {
                // The gas and the camera both end where they began.
                const double share = static_cast<double>(i) / count;
                View view;
                view.time = share * pattern_period;
                view.degrees_above = 24 - 20 * std::cos(2 * std::acos(-1.0) * share);
                view.roll_degrees = 10;
                char name[32];
                std::snprintf(name, sizeof name, "/%04d.png", i);
                save(argv[2] + std::string(name), view, 640, 360, 2);
            }
            return 0;
        }
    } catch (const std::exception& error) {
        std::cerr << "error: " << error.what() << '\n';
        return 1;
    }
    std::cerr << "usage: blackhole still <output.png> [degrees above disc]\n"
                 "       blackhole frames <existing folder> <number of frames>\n";
    return 1;
}
