#pragma once

#include <cmath>
#include <exception>
#include <functional>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>

inline void check(bool condition, const std::string& what) {
    if (!condition) {
        throw std::runtime_error(what);
    }
}

inline void check_close(double actual, double expected, double tolerance,
                        const std::string& what) {
    check(std::abs(actual - expected) <= tolerance,
          what + ": got " + std::to_string(actual) + ", expected " + std::to_string(expected));
}

// Runs the one test named on the command line, so CTest can list them separately.
inline int run_test(int argc, char** argv,
                    const std::map<std::string, std::function<void()>>& tests) {
    const auto test = argc == 2 ? tests.find(argv[1]) : tests.end();
    if (test == tests.end()) {
        std::cerr << "usage: unit_tests <test name>\n";
        return 2;
    }
    try {
        test->second();
    } catch (const std::exception& error) {
        std::cerr << "FAILED: " << error.what() << '\n';
        return 1;
    }
    return 0;
}
