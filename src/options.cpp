#include "options.hpp"

#include <cmath>
#include <cstddef>
#include <exception>
#include <sstream>
#include <stdexcept>

const char* const usage =
    "usage: blackhole <output.png> [options]\n"
    "\n"
    "  --preset P     start from a ready-made look: classic or spinning; any other\n"
    "                 option you give replaces that part of it\n"
    "  --spin S       spin of the black hole, from -0.998 to 0.998 (default 0)\n"
    "  --heat K       hottest gas in kelvin, 2000 to 30000 (default 3200)\n"
    "  --exposure E   brightens or darkens the gas, 0.01 to 1000 (default 1)\n"
    "  --thickness T  depth of the disc as a share of its radius, 0 to 0.1\n"
    "                 (default 0.01); 0 makes it flat, which is faster\n"
    "  --tilt D       degrees the camera sits above the disc, -89 to 89 (default 8)\n"
    "  --roll D       degrees to tilt the picture (default 10)\n"
    "  --distance R   distance of the camera, 30 to 1000 (default 40)\n"
    "  --width W      picture width in pixels, 16 to 7680 (default 1920)\n"
    "  --height H     picture height in pixels, 16 to 4320 (default 1080)\n"
    "  --samples N    N x N rays per pixel, 1 to 16 (default 3)\n"
    "  --frames F     make an animation of F frames instead; the output is then\n"
    "                 an existing folder\n";

namespace {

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

void apply_preset(View& view, const std::string& name) {
    if (name == "spinning") {
        view.spin = 0.95;
        view.hottest = 5500;
        view.exposure = 14;
    } else if (name == "classic") {
        const View normal;
        view.spin = normal.spin;
        view.hottest = normal.hottest;
        view.exposure = normal.exposure;
    } else {
        throw std::invalid_argument("unknown preset " + name + "; use classic or spinning");
    }
}

}  // namespace

Options parse_options(const std::vector<std::string>& words) {
    Options options;
    options.view.roll_degrees = 10;

    // Apply the preset first, wherever it was typed, so that it never
    // overwrites an option the user chose.
    for (std::size_t i = 0; i + 1 < words.size(); ++i) {
        if (words[i].rfind("--", 0) == 0) {
            if (words[i] == "--preset") {
                apply_preset(options.view, words[i + 1]);
            }
            ++i;  // skip this option's value
        }
    }

    for (std::size_t i = 0; i < words.size(); ++i) {
        const std::string& name = words[i];
        if (name.rfind("--", 0) != 0) {
            if (!options.output.empty()) {
                throw std::invalid_argument("only one output can be given");
            }
            options.output = name;
            continue;
        }
        if (i + 1 == words.size()) {
            throw std::invalid_argument(name + " needs a value");
        }
        const std::string& value = words[++i];
        if (name == "--preset") {
            continue;  // already applied
        } else if (name == "--spin") {
            options.view.spin = number(name, value, -0.998, 0.998);
        } else if (name == "--thickness") {
            options.view.thickness = number(name, value, 0, 0.1);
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
