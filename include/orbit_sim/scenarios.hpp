#pragma once

#include <cstddef>

#include "orbit_sim/body.hpp"
#include "orbit_sim/constants.hpp"
#include "orbit_sim/diagnostics.hpp"
#include "orbit_sim/integrator.hpp"

namespace orbit_sim {

// Two-body Earth + satellite in circular LEO (default 500 km altitude).
State make_leo_satellite(double altitude_m = kLeoAltitude, double eccentricity = 0.0);

// Two-body Earth + Moon initialized at perigee in the barycentric frame.
State make_earth_moon();

// Three-body Earth + Moon + LEO satellite for 3D viewer and transfer demo.
State make_earth_moon_satellite(double altitude_m = kLeoAltitude);

// Five-body inner solar system: Sun, Mercury, Venus, Earth, Mars.
State make_inner_solar_system();

// Apply an instantaneous prograde delta-v to body_idx relative to central_idx.
void apply_prograde_burn(State& state, std::size_t body_idx, std::size_t central_idx, double delta_v);

struct HohmannMission {
    std::size_t sat_idx = 1;
    std::size_t central_idx = 0;
    HohmannPlan plan{};
    double t_burn1 = 0.0;
    double t_burn2 = 0.0;
    bool active = false;
    bool burn1_done = false;
    bool burn2_done = false;
};

HohmannMission start_hohmann_mission(const State& state,
                                     std::size_t sat_idx,
                                     std::size_t central_idx,
                                     double target_radius);

// Advance state by dt while splitting steps cleanly at scheduled burn timestamps.
void step_with_hohmann(State& state, double dt, Integrator method, HohmannMission& mission);

}  // namespace orbit_sim
