#include "orbit_sim/scenarios.hpp"

#include <cmath>

namespace orbit_sim {

namespace {

void shift_to_barycentric_frame(State& state) {
    double total_mass = 0.0;
    Vec3 com_pos{0.0, 0.0, 0.0};
    Vec3 com_vel{0.0, 0.0, 0.0};
    for (const auto& b : state.bodies) {
        total_mass += b.mass;
        com_pos += b.pos * b.mass;
        com_vel += b.vel * b.mass;
    }
    if (total_mass <= 0.0) {
        return;
    }
    com_pos = com_pos / total_mass;
    com_vel = com_vel / total_mass;
    for (auto& b : state.bodies) {
        b.pos -= com_pos;
        b.vel -= com_vel;
    }
}

}  // namespace

State make_leo_satellite(double altitude_m, double eccentricity) {
    State s;
    const double r_p = kRadiusEarth + altitude_m;
    const double sat_mass = 1000.0;  // 1-ton spacecraft
    const double mu_total = kG * (kMassEarth + sat_mass);
    const double v_p = std::sqrt((mu_total / r_p) * (1.0 + eccentricity));

    s.bodies.push_back(Body{"Earth", kMassEarth, kRadiusEarth, {0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}});
    s.bodies.push_back(Body{"Satellite", sat_mass, 5.0, {r_p, 0.0, 0.0}, {0.0, v_p, 0.0}});
    shift_to_barycentric_frame(s);
    return s;
}

State make_earth_moon() {
    State s;
    const double mu_total = kG * (kMassEarth + kMassMoon);
    const double r_p = kEarthMoonSemiMajor * (1.0 - kEarthMoonEcc);
    const double v_p = std::sqrt((mu_total / r_p) * (1.0 + kEarthMoonEcc));

    s.bodies.push_back(Body{"Earth", kMassEarth, kRadiusEarth, {0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}});
    s.bodies.push_back(Body{"Moon", kMassMoon, kRadiusMoon, {r_p, 0.0, 0.0}, {0.0, v_p, 0.0}});
    shift_to_barycentric_frame(s);
    return s;
}

State make_earth_moon_satellite(double altitude_m) {
    State s = make_earth_moon();
    const Body& earth = s.bodies[0];
    const double r_sat = kRadiusEarth + altitude_m;
    const double sat_mass = 1000.0;
    const double v_sat = std::sqrt(kMuEarth / r_sat);

    s.bodies.push_back(Body{
        "Satellite",
        sat_mass,
        5.0,
        earth.pos + Vec3{r_sat, 0.0, 0.0},
        earth.vel + Vec3{0.0, v_sat, 0.0}
    });
    shift_to_barycentric_frame(s);
    return s;
}

State make_inner_solar_system() {
    State s;
    s.bodies.push_back(Body{"Sun", kMassSun, kRadiusSun, {0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}});

    struct PlanetSpec {
        const char* name;
        double mass;
        double radius;
        double a_au;
        double ecc;
        double phase_rad;
    };

    const PlanetSpec planets[] = {
        {"Mercury", kMassMercury, 2.4397e6, 0.387098, 0.205630, 0.0},
        {"Venus",   kMassVenus,   6.0518e6, 0.723332, 0.006772, 1.1},
        {"Earth",   kMassEarth,   kRadiusEarth, 1.000001, 0.016708, 2.2},
        {"Mars",    kMassMars,    3.3895e6, 1.523679, 0.093400, 3.6}
    };

    for (const auto& p : planets) {
        const double a = p.a_au * kAU;
        const double r_p = a * (1.0 - p.ecc);
        const double mu = kG * (kMassSun + p.mass);
        const double v_p = std::sqrt((mu / r_p) * (1.0 + p.ecc));
        const double c = std::cos(p.phase_rad);
        const double sn = std::sin(p.phase_rad);
        const Vec3 pos{r_p * c, r_p * sn, 0.0};
        const Vec3 vel{-v_p * sn, v_p * c, 0.0};
        s.bodies.push_back(Body{p.name, p.mass, p.radius, pos, vel});
    }

    shift_to_barycentric_frame(s);
    return s;
}

void apply_prograde_burn(State& state, std::size_t body_idx, std::size_t central_idx, double delta_v) {
    const Vec3 v_rel = state.bodies[body_idx].vel - state.bodies[central_idx].vel;
    const Vec3 dir = normalized(v_rel);
    state.bodies[body_idx].vel += dir * delta_v;
}

HohmannMission start_hohmann_mission(const State& state,
                                     std::size_t sat_idx,
                                     std::size_t central_idx,
                                     double target_radius) {
    HohmannMission m;
    m.sat_idx = sat_idx;
    m.central_idx = central_idx;
    const double r1 = norm(state.bodies[sat_idx].pos - state.bodies[central_idx].pos);
    const double mu = kG * (state.bodies[central_idx].mass + state.bodies[sat_idx].mass);
    m.plan = compute_hohmann(r1, target_radius, mu);
    m.t_burn1 = state.time;
    m.t_burn2 = state.time + m.plan.transfer_time;
    m.active = true;
    m.burn1_done = false;
    m.burn2_done = false;
    return m;
}

void step_with_hohmann(State& state, double dt, Integrator method, HohmannMission& mission) {
    if (!mission.active) {
        step(state, dt, method);
        return;
    }

    double remaining = dt;

    if (!mission.burn1_done && state.time + remaining >= mission.t_burn1) {
        const double pre = mission.t_burn1 - state.time;
        if (pre > 0.0) {
            step(state, pre, method);
            remaining -= pre;
        }
        apply_prograde_burn(state, mission.sat_idx, mission.central_idx, mission.plan.dv1);
        mission.burn1_done = true;
    }

    if (mission.burn1_done && !mission.burn2_done && state.time + remaining >= mission.t_burn2) {
        const double pre = mission.t_burn2 - state.time;
        if (pre > 0.0) {
            step(state, pre, method);
            remaining -= pre;
        }
        apply_prograde_burn(state, mission.sat_idx, mission.central_idx, mission.plan.dv2);
        mission.burn2_done = true;
        mission.active = false;
    }

    if (remaining > 1e-12) {
        step(state, remaining, method);
    }
}

}  // namespace orbit_sim
