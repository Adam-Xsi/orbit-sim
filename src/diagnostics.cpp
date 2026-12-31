#include "orbit_sim/diagnostics.hpp"

#include <cmath>

#include "orbit_sim/constants.hpp"

namespace orbit_sim {

double kinetic_energy(const State& state) {
    double ke = 0.0;
    for (const auto& b : state.bodies) {
        ke += 0.5 * b.mass * norm_sq(b.vel);
    }
    return ke;
}

double potential_energy(const State& state) {
    double pe = 0.0;
    const std::size_t n = state.bodies.size();
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = i + 1; j < n; ++j) {
            const double dist = norm(state.bodies[j].pos - state.bodies[i].pos);
            if (dist > 0.0) {
                pe -= kG * state.bodies[i].mass * state.bodies[j].mass / dist;
            }
        }
    }
    return pe;
}

double total_energy(const State& state) {
    return kinetic_energy(state) + potential_energy(state);
}

Vec3 angular_momentum(const State& state) {
    Vec3 L{0.0, 0.0, 0.0};
    for (const auto& b : state.bodies) {
        L += cross(b.pos, b.vel) * b.mass;
    }
    return L;
}

Vec3 center_of_mass(const State& state) {
    Vec3 weighted{0.0, 0.0, 0.0};
    double total_mass = 0.0;
    for (const auto& b : state.bodies) {
        weighted += b.pos * b.mass;
        total_mass += b.mass;
    }
    if (total_mass <= 0.0) {
        return {0.0, 0.0, 0.0};
    }
    return weighted / total_mass;
}

double kepler_period(double semi_major_axis_m, double mu) {
    return kTwoPi * std::sqrt((semi_major_axis_m * semi_major_axis_m * semi_major_axis_m) / mu);
}

double circular_speed(double radius, double mu) {
    return std::sqrt(mu / radius);
}

double specific_orbital_energy(const Vec3& r, const Vec3& v, double mu) {
    return 0.5 * norm_sq(v) - mu / norm(r);
}

double semi_major_axis(const Vec3& r, const Vec3& v, double mu) {
    const double eps = specific_orbital_energy(r, v, mu);
    return -mu / (2.0 * eps);
}

double orbital_eccentricity(const Vec3& r, const Vec3& v, double mu) {
    const Vec3 h = cross(r, v);
    const Vec3 e_vec = cross(v, h) / mu - normalized(r);
    return norm(e_vec);
}

HohmannPlan compute_hohmann(double r1, double r2, double mu) {
    HohmannPlan plan;
    plan.r1 = r1;
    plan.r2 = r2;
    plan.v_c1 = std::sqrt(mu / r1);
    plan.v_c2 = std::sqrt(mu / r2);
    plan.a_transfer = 0.5 * (r1 + r2);
    const double v_perigee = std::sqrt(mu * (2.0 / r1 - 1.0 / plan.a_transfer));
    const double v_apogee = std::sqrt(mu * (2.0 / r2 - 1.0 / plan.a_transfer));
    plan.dv1 = v_perigee - plan.v_c1;
    plan.dv2 = plan.v_c2 - v_apogee;
    plan.dv_total = std::abs(plan.dv1) + std::abs(plan.dv2);
    plan.transfer_time = kPi * std::sqrt((plan.a_transfer * plan.a_transfer * plan.a_transfer) / mu);
    return plan;
}

}  // namespace orbit_sim
