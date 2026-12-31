#pragma once

#include <string>
#include <vector>

#include "orbit_sim/vec3.hpp"

namespace orbit_sim {

struct Body {
    std::string name;
    double mass = 0.0;    // [kg]
    double radius = 0.0;  // [m]
    Vec3 pos{};           // [m]
    Vec3 vel{};           // [m/s]
};

struct State {
    double time = 0.0;    // [s]
    std::vector<Body> bodies;
};

void compute_accelerations(const std::vector<Body>& bodies, std::vector<Vec3>& acc);

}  // namespace orbit_sim
