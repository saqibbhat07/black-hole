#pragma once

#include <cmath>
#include <cstddef>

#include "vec3.hpp"

// Several numbers that are worked on together, one for each light ray. Loops
// this simple are turned by the compiler into instructions that handle more
// than one number at a time.
struct Lanes {
    static constexpr std::size_t count = 8;
    double v[count];

    Lanes(double same = 0) {
        for (double& x : v) x = same;
    }
};

inline Lanes operator+(const Lanes& a, const Lanes& b) {
    Lanes out;
    for (std::size_t i = 0; i < Lanes::count; ++i) out.v[i] = a.v[i] + b.v[i];
    return out;
}
inline Lanes operator-(const Lanes& a, const Lanes& b) {
    Lanes out;
    for (std::size_t i = 0; i < Lanes::count; ++i) out.v[i] = a.v[i] - b.v[i];
    return out;
}
inline Lanes operator*(const Lanes& a, const Lanes& b) {
    Lanes out;
    for (std::size_t i = 0; i < Lanes::count; ++i) out.v[i] = a.v[i] * b.v[i];
    return out;
}
inline Lanes operator/(const Lanes& a, const Lanes& b) {
    Lanes out;
    for (std::size_t i = 0; i < Lanes::count; ++i) out.v[i] = a.v[i] / b.v[i];
    return out;
}
inline Lanes operator-(const Lanes& a) { return -1.0 * a; }
inline Lanes sqrt(const Lanes& a) {
    Lanes out;
    for (std::size_t i = 0; i < Lanes::count; ++i) out.v[i] = std::sqrt(a.v[i]);
    return out;
}

// In each lane, `yes` if a <= b and otherwise `no`. If a or b is not a number,
// the answer is `no`.
inline Lanes if_at_most(const Lanes& a, const Lanes& b, const Lanes& yes, const Lanes& no) {
    Lanes out;
    for (std::size_t i = 0; i < Lanes::count; ++i) out.v[i] = a.v[i] <= b.v[i] ? yes.v[i] : no.v[i];
    return out;
}

// One point or direction for each lane.
struct LaneVec3 {
    Lanes x, y, z;

    Vec3 get(std::size_t lane) const { return {x.v[lane], y.v[lane], z.v[lane]}; }
    void set(std::size_t lane, Vec3 value) {
        x.v[lane] = value.x;
        y.v[lane] = value.y;
        z.v[lane] = value.z;
    }
};

inline LaneVec3 operator+(const LaneVec3& a, const LaneVec3& b) {
    return {a.x + b.x, a.y + b.y, a.z + b.z};
}
inline LaneVec3 operator-(const LaneVec3& a, const LaneVec3& b) {
    return {a.x - b.x, a.y - b.y, a.z - b.z};
}
inline LaneVec3 operator*(const Lanes& s, const LaneVec3& a) {
    return {s * a.x, s * a.y, s * a.z};
}
inline Lanes dot(const LaneVec3& a, const LaneVec3& b) {
    return a.x * b.x + a.y * b.y + a.z * b.z;
}
inline Lanes length(const LaneVec3& a) { return sqrt(dot(a, a)); }
inline LaneVec3 if_at_most(const Lanes& a, const Lanes& b, const LaneVec3& yes,
                           const LaneVec3& no) {
    return {if_at_most(a, b, yes.x, no.x), if_at_most(a, b, yes.y, no.y),
            if_at_most(a, b, yes.z, no.z)};
}
