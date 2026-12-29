#pragma once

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
    double roll_degrees = 0;     // tilts the picture
    double time = 0;             // moves the gas round
};

// Light arriving at each pixel, before it is turned into screen colours.
std::vector<Vec3> render_light(const View& view, int width, int height, int samples);

// Adds a camera-like glow around bright areas and converts to screen colours.
Image develop(std::vector<Vec3> light, int width, int height);
