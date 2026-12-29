#include <cmath>
#include <cstdio>
#include <exception>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>

#include "disc.hpp"
#include "options.hpp"
#include "png.hpp"
#include "render.hpp"

namespace {

// Shows progress on one line that keeps being rewritten. It goes to standard
// error, which keeps it apart from normal output.
Progress show_progress(const std::string& label) {
    return [label, shown = -1](int done, int total) mutable {
        const int percent = static_cast<int>(100LL * done / total);
        if (percent != shown) {
            shown = percent;
            std::cerr << '\r' << label << ": " << percent << '%'
                      << (done == total ? "\n" : "") << std::flush;
        }
    };
}

void save(const std::string& filename, const View& view, const Options& options,
          const std::string& label) {
    const auto light = render_light(view, options.width, options.height, options.samples,
                                    show_progress(label));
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
        save(options.output + name, view, options,
             "Frame " + std::to_string(i + 1) + " of " + std::to_string(options.frames));
    }
}

}  // namespace

int main(int argc, char** argv) {
    try {
        const Options options = parse_options({argv + 1, argv + argc});
        if (options.frames > 0) {
            save_frames(options);
        } else {
            save(options.output, options.view, options, "Rendering");
        }
    } catch (const std::invalid_argument& error) {
        std::cerr << "error: " << error.what() << "\n\n" << usage;
        return 1;
    } catch (const std::exception& error) {
        std::cerr << "error: " << error.what() << '\n';
        return 1;
    }
}
