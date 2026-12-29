#pragma once

#include <string>
#include <vector>

#include "render.hpp"

struct Options {
    std::string output;
    View view;
    int width = 1920;
    int height = 1080;
    int samples = 3;
    int frames = 0;
};

// Help text that lists every option.
extern const char* const usage;

// Reads the words typed after the program's name. Throws
// std::invalid_argument, with a message for the user, if they make no sense.
Options parse_options(const std::vector<std::string>& words);
