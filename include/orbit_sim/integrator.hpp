#pragma once

#include <cstddef>
#include <string_view>

#include "orbit_sim/body.hpp"

namespace orbit_sim {

enum class Integrator {
    RK4,
    VelocityVerlet,
    Yoshida4
};

std::string_view integrator_name(Integrator method);

void step_rk4(State& state, double dt);
void step_verlet(State& state, double dt);
void step_yoshida4(State& state, double dt);

void step(State& state, double dt, Integrator method);
void advance(State& state, double dt, std::size_t steps, Integrator method);

}  // namespace orbit_sim
