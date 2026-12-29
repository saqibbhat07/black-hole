#pragma once

#include <cstddef>
#include <optional>

#include "lanes.hpp"
#include "vec3.hpp"

// Light paths around a black hole that may spin (Kerr metric).
// Units: G = c = mass = 1. The spin axis is +y, and a positive spin turns from
// +z towards +x. Positions use Kerr-Schild coordinates, which stay well behaved
// at the event horizon.

struct Photon {
    Vec3 position;
    Vec3 momentum;  // the photon's energy, as seen from far away, is always 1

    // Angular momentum about the spin axis. It never changes along a path.
    double spin_momentum() const { return position.z * momentum.x - position.x * momentum.z; }
};

class BlackHole {
public:
    // Spin runs from -1 to 1 and must be strictly between them.
    explicit BlackHole(double spin);

    double spin() const { return spin_; }
    double horizon() const;

    // Distance label used in the Kerr formulas. Without spin it is simply the
    // distance from the centre.
    double radius(Vec3 position) const;

    Vec3 velocity(const Photon& photon) const;

    // Zero for a real light ray, so it measures the error of a computed path.
    double null_error(const Photon& photon) const;

    bool swallowed(const Photon& photon) const;

    // Follows a ray until it falls in (returns true) or gets far away (false).
    // The photon is left at its final position.
    bool falls_in(Photon& photon, double far_away) const;

private:
    double spin_;
};

// Follows several photons at once, which is much faster than one at a time.
// Each has its own lane, and lanes never affect each other. The length of each
// step is chosen to keep the error small.
class LightPaths {
public:
    static constexpr std::size_t lanes = Lanes::count;

    explicit LightPaths(const BlackHole& hole);

    // Starts following a new photon, replacing any that was in this lane.
    void start(std::size_t lane, const Photon& photon);
    // Keeps a lane that is no longer needed at rest.
    void stop(std::size_t lane);

    // Tries one step in every lane. A lane whose step turns out to be too long
    // stays where it is, and tries a shorter one next time.
    void advance();

    Photon photon(std::size_t lane) const;
    Vec3 velocity(std::size_t lane) const { return slope_.position.get(lane); }

    // The point where the lane's last step met the plane y = 0, if it did.
    std::optional<Photon> disc_crossing(std::size_t lane) const;

    // How far the path's own parameter moved during the lane's last step. Zero
    // if the step was too long and has to be tried again.
    double step_size(std::size_t lane) const { return size_.v[lane]; }
    // A point on the last step, from 0 at its start to 1 at its end.
    Vec3 along_step(std::size_t lane, double share) const;

private:
    // A photon's position and momentum in each lane, or how fast they change.
    struct State {
        LaneVec3 position;
        LaneVec3 momentum;
    };

    double spin_;
    State now_, slope_;
    State before_, slope_before_;  // at the start of the last step
    LaneVec3 bend_;                // shapes the path between the two
    Lanes size_;                   // of the last step
    Lanes next_size_;              // to try next
};

// Someone hovering at a fixed point, who can look in any direction.
class Observer {
public:
    // Throws std::invalid_argument where hovering is impossible.
    Observer(const BlackHole& hole, Vec3 position);

    // The light ray leaving in the direction the observer sees as `direction`.
    Photon look(Vec3 direction) const;

    // Frequency this observer measures for light of frequency 1 far away.
    double blueshift() const { return blueshift_; }

private:
    Vec3 position_;
    Vec3 axes_[3];   // directions the observer sees as outward and two sideways
    Vec3 momenta_[3];
    Vec3 rest_momentum_;
    double energies_[3];
    double blueshift_;
};
