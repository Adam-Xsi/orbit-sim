#include <cmath>
#include <cstddef>

#include "orbit_sim/constants.hpp"
#include "orbit_sim/diagnostics.hpp"
#include "orbit_sim/integrator.hpp"
#include "orbit_sim/scenarios.hpp"

using namespace orbit_sim;

namespace {

int g_scenario = 0;
Integrator g_integrator = Integrator::Yoshida4;
State g_state;
HohmannMission g_mission;
double g_ref_energy = 1.0;
double g_ref_angmom = 1.0;

Integrator to_integrator(int id) {
    if (id == 1) return Integrator::VelocityVerlet;
    if (id == 2) return Integrator::RK4;
    return Integrator::Yoshida4;
}

void reset_reference_invariants() {
    g_ref_energy = total_energy(g_state);
    g_ref_angmom = norm(angular_momentum(g_state));
    if (std::abs(g_ref_energy) < 1e-30) g_ref_energy = 1.0;
    if (g_ref_angmom < 1e-30) g_ref_angmom = 1.0;
}

}  // namespace

extern "C" {

void sim_init(int scenario_id, int integrator_id) {
    g_scenario = scenario_id;
    g_integrator = to_integrator(integrator_id);
    g_mission = HohmannMission{};

    if (scenario_id == 0) {
        // Pure 2-body Earth + LEO satellite for exact Hohmann transfer,
        // plus Moon visual orbit in JS or 3-body mode:
        // Use Earth + Moon + LEO satellite (3-body) so Moon is physically simulated too!
        g_state = make_earth_moon_satellite(kLeoAltitude);
    } else if (scenario_id == 1) {
        g_state = make_earth_moon();
    } else {
        g_state = make_inner_solar_system();
    }
    reset_reference_invariants();
}

void sim_set_integrator(int integrator_id) {
    g_integrator = to_integrator(integrator_id);
}

void sim_trigger_hohmann() {
    if (g_scenario != 0 || g_state.bodies.size() < 3) {
        return;
    }
    if (g_mission.active || g_mission.burn2_done) {
        return;
    }
    // Satellite is index 2, Earth is index 0
    g_mission = start_hohmann_mission(g_state, 2, 0, kGeoRadius);
}

void sim_step(double dt, int substeps) {
    if (substeps < 1) substeps = 1;
    const double sub_dt = dt / static_cast<double>(substeps);
    for (int i = 0; i < substeps; ++i) {
        const bool b1_before = g_mission.burn1_done;
        const bool b2_before = g_mission.burn2_done;
        if (g_mission.active) {
            step_with_hohmann(g_state, sub_dt, g_integrator, g_mission);
        } else {
            step(g_state, sub_dt, g_integrator);
        }
        // Re-baseline energy/momentum reference right after an impulsive thruster burn
        if ((!b1_before && g_mission.burn1_done) || (!b2_before && g_mission.burn2_done)) {
            reset_reference_invariants();
        }
    }
}

int sim_body_count() {
    return static_cast<int>(g_state.bodies.size());
}

void sim_get_body_pos(int idx, double* out_xyz) {
    if (idx < 0 || static_cast<std::size_t>(idx) >= g_state.bodies.size()) return;
    const Vec3& p = g_state.bodies[static_cast<std::size_t>(idx)].pos;
    out_xyz[0] = p.x;
    out_xyz[1] = p.y;
    out_xyz[2] = p.z;
}

double sim_get_time() {
    return g_state.time;
}

double sim_get_altitude_km() {
    if (g_scenario == 0 && g_state.bodies.size() >= 3) {
        const double r = norm(g_state.bodies[2].pos - g_state.bodies[0].pos);
        return (r - kRadiusEarth) / 1000.0;
    }
    if (g_scenario == 1 && g_state.bodies.size() >= 2) {
        const double r = norm(g_state.bodies[1].pos - g_state.bodies[0].pos);
        return r / 1000.0;
    }
    if (g_scenario == 2 && g_state.bodies.size() >= 4) {
        const double r = norm(g_state.bodies[3].pos - g_state.bodies[0].pos);
        return r / 1000.0;
    }
    return 0.0;
}

double sim_get_speed_km_s() {
    if (g_scenario == 0 && g_state.bodies.size() >= 3) {
        return norm(g_state.bodies[2].vel - g_state.bodies[0].vel) / 1000.0;
    }
    if (g_scenario == 1 && g_state.bodies.size() >= 2) {
        return norm(g_state.bodies[1].vel - g_state.bodies[0].vel) / 1000.0;
    }
    if (g_scenario == 2 && g_state.bodies.size() >= 4) {
        return norm(g_state.bodies[3].vel - g_state.bodies[0].vel) / 1000.0;
    }
    return 0.0;
}

double sim_get_energy_drift() {
    return (total_energy(g_state) - g_ref_energy) / std::abs(g_ref_energy);
}

double sim_get_angmom_drift() {
    return (norm(angular_momentum(g_state)) - g_ref_angmom) / g_ref_angmom;
}

int sim_get_hohmann_state() {
    if (g_mission.burn2_done) return 2;
    if (g_mission.burn1_done) return 1;
    return 0;
}

double sim_get_hohmann_dv1() { return g_mission.plan.dv1; }
double sim_get_hohmann_dv2() { return g_mission.plan.dv2; }
double sim_get_hohmann_transfer_s() { return g_mission.plan.transfer_time; }
double sim_get_hohmann_eta_s() {
    if (!g_mission.active || !g_mission.burn1_done || g_mission.burn2_done) return 0.0;
    const double rem = g_mission.t_burn2 - g_state.time;
    return rem > 0.0 ? rem : 0.0;
}

}  // extern "C"
