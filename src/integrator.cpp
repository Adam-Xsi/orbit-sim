#include "orbit_sim/integrator.hpp"

#include <cmath>
#include <vector>

#include "orbit_sim/constants.hpp"

namespace orbit_sim {

void compute_accelerations(const std::vector<Body>& bodies, std::vector<Vec3>& acc) {
    const std::size_t n = bodies.size();
    acc.assign(n, Vec3{0.0, 0.0, 0.0});

    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = i + 1; j < n; ++j) {
            const Vec3 r = bodies[j].pos - bodies[i].pos;
            const double dist_sq = norm_sq(r);
            if (dist_sq <= 0.0) {
                continue;
            }
            const double dist = std::sqrt(dist_sq);
            const double inv_dist3 = 1.0 / (dist_sq * dist);
            const Vec3 f = r * (kG * inv_dist3);
            acc[i] += f * bodies[j].mass;
            acc[j] -= f * bodies[i].mass;
        }
    }
}

std::string_view integrator_name(Integrator method) {
    switch (method) {
        case Integrator::RK4:
            return "rk4";
        case Integrator::VelocityVerlet:
            return "verlet";
        case Integrator::Yoshida4:
            return "yoshida4";
    }
    return "unknown";
}

void step_rk4(State& state, double dt) {
    const std::size_t n = state.bodies.size();
    std::vector<Body> work = state.bodies;
    std::vector<Vec3> k1_v(n), k2_v(n), k3_v(n), k4_v(n);
    std::vector<Vec3> k1_a(n), k2_a(n), k3_a(n), k4_a(n);

    // Stage 1
    compute_accelerations(state.bodies, k1_a);
    for (std::size_t i = 0; i < n; ++i) {
        k1_v[i] = state.bodies[i].vel;
        work[i].pos = state.bodies[i].pos + k1_v[i] * (0.5 * dt);
        work[i].vel = state.bodies[i].vel + k1_a[i] * (0.5 * dt);
    }

    // Stage 2
    compute_accelerations(work, k2_a);
    for (std::size_t i = 0; i < n; ++i) {
        k2_v[i] = work[i].vel;
        work[i].pos = state.bodies[i].pos + k2_v[i] * (0.5 * dt);
        work[i].vel = state.bodies[i].vel + k2_a[i] * (0.5 * dt);
    }

    // Stage 3
    compute_accelerations(work, k3_a);
    for (std::size_t i = 0; i < n; ++i) {
        k3_v[i] = work[i].vel;
        work[i].pos = state.bodies[i].pos + k3_v[i] * dt;
        work[i].vel = state.bodies[i].vel + k3_a[i] * dt;
    }

    // Stage 4
    compute_accelerations(work, k4_a);
    for (std::size_t i = 0; i < n; ++i) {
        k4_v[i] = work[i].vel;
        state.bodies[i].pos += (k1_v[i] + 2.0 * k2_v[i] + 2.0 * k3_v[i] + k4_v[i]) * (dt / 6.0);
        state.bodies[i].vel += (k1_a[i] + 2.0 * k2_a[i] + 2.0 * k3_a[i] + k4_a[i]) * (dt / 6.0);
    }

    state.time += dt;
}

void step_verlet(State& state, double dt) {
    const std::size_t n = state.bodies.size();
    std::vector<Vec3> acc(n);

    compute_accelerations(state.bodies, acc);
    for (std::size_t i = 0; i < n; ++i) {
        state.bodies[i].vel += acc[i] * (0.5 * dt);
        state.bodies[i].pos += state.bodies[i].vel * dt;
    }

    compute_accelerations(state.bodies, acc);
    for (std::size_t i = 0; i < n; ++i) {
        state.bodies[i].vel += acc[i] * (0.5 * dt);
    }

    state.time += dt;
}

void step_yoshida4(State& state, double dt) {
    // 4th-order symplectic Yoshida (1990) / Forest-Ruth coefficients
    static const double kCbrt2 = std::cbrt(2.0);
    static const double kW1 = 1.0 / (2.0 - kCbrt2);
    static const double kW0 = -kCbrt2 * kW1;
    static const double kC[4] = {0.5 * kW1, 0.5 * (kW0 + kW1), 0.5 * (kW0 + kW1), 0.5 * kW1};
    static const double kD[3] = {kW1, kW0, kW1};

    const std::size_t n = state.bodies.size();
    std::vector<Vec3> acc(n);

    for (int stage = 0; stage < 3; ++stage) {
        const double drift = kC[stage] * dt;
        for (std::size_t i = 0; i < n; ++i) {
            state.bodies[i].pos += state.bodies[i].vel * drift;
        }
        compute_accelerations(state.bodies, acc);
        const double kick = kD[stage] * dt;
        for (std::size_t i = 0; i < n; ++i) {
            state.bodies[i].vel += acc[i] * kick;
        }
    }

    const double final_drift = kC[3] * dt;
    for (std::size_t i = 0; i < n; ++i) {
        state.bodies[i].pos += state.bodies[i].vel * final_drift;
    }

    state.time += dt;
}

void step(State& state, double dt, Integrator method) {
    switch (method) {
        case Integrator::RK4:
            step_rk4(state, dt);
            return;
        case Integrator::VelocityVerlet:
            step_verlet(state, dt);
            return;
        case Integrator::Yoshida4:
            step_yoshida4(state, dt);
            return;
    }
}

void advance(State& state, double dt, std::size_t steps, Integrator method) {
    for (std::size_t i = 0; i < steps; ++i) {
        step(state, dt, method);
    }
}

}  // namespace orbit_sim
