#include <cmath>
#include <cstdio>
#include <exception>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>

#include "disc.hpp"
#include "png.hpp"
#include "render.hpp"

namespace {

constexpr const char* usage =
    "usage: blackhole <output.png> [options]\n"
    "\n"
    "  --spin S       spin of the black hole, from -0.998 to 0.998 (default 0)\n"
    "  --heat K       hottest gas in kelvin, 2000 to 30000 (default 3200)\n"
    "  --exposure E   brightens or darkens the gas, 0.01 to 1000 (default 1)\n"
    "  --tilt D       degrees the camera sits above the disc, -89 to 89 (default 8)\n"
    "  --roll D       degrees to tilt the picture (default 10)\n"
    "  --distance R   distance of the camera, 30 to 1000 (default 40)\n"
    "  --width W      picture width in pixels, 16 to 7680 (default 1920)\n"
    "  --height H     picture height in pixels, 16 to 4320 (default 1080)\n"
    "  --samples N    N x N rays per pixel, 1 to 16 (default 3)\n"
    "  --frames F     make an animation of F frames instead; the output is then\n"
    "                 an existing folder\n";

struct Options {
    std::string output;
    View view;
    int width = 1920;
    int height = 1080;
    int samples = 3;
    int frames = 0;
};

double number(const std::string& name, const std::string& text, double low, double high) {
    std::size_t used = 0;
    double value = 0;
    try {
        value = std::stod(text, &used);
    } catch (const std::exception&) {
        used = 0;
    }
    if (used == 0 || used != text.size() || !(value >= low && value <= high)) {
        std::ostringstream message;
        message << name << " must be a number from " << low << " to " << high;
        throw std::invalid_argument(message.str());
    }
    return value;
}

int whole_number(const std::string& name, const std::string& text, int low, int high) {
    const double value = number(name, text, low, high);
    if (value != std::floor(value)) {
        throw std::invalid_argument(name + " must be a whole number");
    }
    return static_cast<int>(value);
}

Options parse(int argc, char** argv) {
    Options options;
    options.view.roll_degrees = 10;
    for (int i = 1; i < argc; ++i) {
        const std::string name = argv[i];
        if (name.rfind("--", 0) != 0) {
            if (!options.output.empty()) {
                throw std::invalid_argument("only one output can be given");
            }
            options.output = name;
            continue;
        }
        if (i + 1 == argc) {
            throw std::invalid_argument(name + " needs a value");
        }
        const std::string value = argv[++i];
        if (name == "--spin") {
            options.view.spin = number(name, value, -0.998, 0.998);
        } else if (name == "--heat") {
            options.view.hottest = number(name, value, 2000, 30000);
        } else if (name == "--exposure") {
            options.view.exposure = number(name, value, 0.01, 1000);
        } else if (name == "--tilt") {
            options.view.degrees_above = number(name, value, -89, 89);
        } else if (name == "--roll") {
            options.view.roll_degrees = number(name, value, -360, 360);
        } else if (name == "--distance") {
            options.view.distance = number(name, value, 30, 1000);
        } else if (name == "--width") {
            options.width = whole_number(name, value, 16, 7680);
        } else if (name == "--height") {
            options.height = whole_number(name, value, 16, 4320);
        } else if (name == "--samples") {
            options.samples = whole_number(name, value, 1, 16);
        } else if (name == "--frames") {
            options.frames = whole_number(name, value, 1, 9999);
        } else {
            throw std::invalid_argument("unknown option " + name);
        }
    }
    if (options.output.empty()) {
        throw std::invalid_argument("no output given");
    }
    return options;
}

void save(const std::string& filename, const View& view, const Options& options) {
    const auto light = render_light(view, options.width, options.height, options.samples);
    const auto png = encode_png(develop(light, options.width, options.height));
    std::ofstream out(filename, std::ios::binary);
    out.write(reinterpret_cast<const char*>(png.data()), static_cast<std::streamsize>(png.size()));
    out.close();
    if (!out) {
        throw std::runtime_error("could not write " + filename);
    }
}

void save_frames(const Options& options) {
    for (int i = 0; i < options.frames; ++i) {
        // The gas and the camera both end where they began.
        const double share = static_cast<double>(i) / options.frames;
        View view = options.view;
        view.time = share * pattern_period;
        view.degrees_above = 24 - 20 * std::cos(2 * std::acos(-1.0) * share);
        char name[32];
        std::snprintf(name, sizeof name, "/%04d.png", i);
        save(options.output + name, view, options);
    }
}

}  // namespace

int main(int argc, char** argv) {
    try {
        const Options options = parse(argc, argv);
        if (options.frames > 0) {
            save_frames(options);
        } else {
            save(options.output, options.view, options);
        }
    } catch (const std::invalid_argument& error) {
        std::cerr << "error: " << error.what() << "\n\n" << usage;
        return 1;
    } catch (const std::exception& error) {
        std::cerr << "error: " << error.what() << '\n';
        return 1;
    }
}
