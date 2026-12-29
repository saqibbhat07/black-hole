#pragma once

#include <functional>
#include <vector>

#include "png.hpp"
#include "vec3.hpp"

struct View {
    double spin = 0;             // of the black hole, from -1 to 1
    double hottest = 3200;       // temperature of the hottest gas, in kelvin
    double exposure = 1;         // brightens or darkens the gas
    double distance = 40;        // from the black hole's centre
    double degrees_above = 8;    // height above the plane of the disc
    double degrees_wide = 62;    // width of the view, as an angle
    double thickness = 0.01;     // of the disc, as a share of its radius; 0 is flat
    double roll_degrees = 0;     // tilts the picture
    double time = 0;             // moves the gas round
    double gas_step = 0.6;       // smaller is slower and more accurate, for a thick disc
};

// Called with the number of rows finished so far and the total number of rows.
using Progress = std::function<void(int done, int total)>;

// Light arriving at each pixel, before it is turned into screen colours.
// If given, `progress` is called after every row, by one thread at a time and
// with `done` going up by 1 each time. It must not throw.
std::vector<Vec3> render_light(const View& view, int width, int height, int samples,
                               const Progress& progress = nullptr);

// Adds a camera-like glow around bright areas and converts to screen colours.
Image develop(std::vector<Vec3> light, int width, int height);
