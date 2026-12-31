#include <cmath>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

#include "orbit_sim/constants.hpp"
#include "orbit_sim/diagnostics.hpp"
#include "orbit_sim/integrator.hpp"
#include "orbit_sim/scenarios.hpp"

using namespace orbit_sim;

namespace {

int g_failures = 0;
int g_checks = 0;

void check(bool cond, const char* expr, int line, const std::string& detail = "") {
    ++g_checks;
    if (!cond) {
        ++g_failures;
        std::cerr << "[FAIL] line " << line << ": " << expr;
        if (!detail.empty()) {
            std::cerr << " (" << detail << ")";
        }
        std::cerr << "\n";
    }
}

#define CHECK(expr) check((expr), #expr, __LINE__)
#define CHECK_MSG(expr, msg) check((expr), #expr, __LINE__, (msg))

double fit_log_log_slope(const std::vector<double>& dts, const std::vector<double>& errs) {
    const std::size_t n = dts.size();
    double sx = 0.0, sy = 0.0, sxx = 0.0, sxy = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        const double x = std::log(dts[i]);
        const double y = std::log(errs[i]);
        sx += x;
        sy += y;
        sxx += x * x;
        sxy += x * y;
    }
    const double dn = static_cast<double>(n);
    return (dn * sxy - sx * sy) / (dn * sxx - sx * sx);
}

void test_vec3_math() {
    const Vec3 a{1.0, 2.0, 3.0};
    const Vec3 b{4.0, -5.0, 6.0};
    CHECK(std::abs(dot(a, b) - 12.0) < 1e-12);
    const Vec3 c = cross(a, b);
    CHECK(std::abs(dot(c, a)) < 1e-12);
    CHECK(std::abs(dot(c, b)) < 1e-12);
    CHECK(std::abs(norm(normalized(a)) - 1.0) < 1e-12);
}

void test_kepler_third_law() {
    State s = make_leo_satellite(kLeoAltitude, 0.0);
    const double r0 = norm(s.bodies[1].pos - s.bodies[0].pos);
    const double mu = kG * (s.bodies[0].mass + s.bodies[1].mass);
    const double T_analytic = kepler_period(r0, mu);

    const double dt = 5.0;
    const int target_orbits = 10;
    std::vector<double> crossings;
    double prev_y = (s.bodies[1].pos - s.bodies[0].pos).y;
    double prev_t = s.time;

    const std::size_t max_steps = static_cast<std::size_t>((T_analytic * (target_orbits + 1)) / dt);
    for (std::size_t i = 0; i < max_steps && static_cast<int>(crossings.size()) < target_orbits; ++i) {
        step(s, dt, Integrator::Yoshida4);
        const Vec3 rel = s.bodies[1].pos - s.bodies[0].pos;
        if (prev_y < 0.0 && rel.y >= 0.0) {
            const double frac = -prev_y / (rel.y - prev_y);
            crossings.push_back(prev_t + frac * dt);
        }
        prev_y = rel.y;
        prev_t = s.time;
    }

    CHECK(static_cast<int>(crossings.size()) == target_orbits);
    const double T_measured = crossings.back() / static_cast<double>(target_orbits);
    const double rel_err = std::abs(T_measured - T_analytic) / T_analytic;
    std::cout << "Kepler 3rd law (500 km LEO): T_analytic=" << std::fixed << std::setprecision(6)
              << T_analytic << " s, T_measured=" << T_measured << " s, rel_err="
              << std::scientific << rel_err << "\n";
    CHECK_MSG(rel_err < 1e-8, "rel_err=" + std::to_string(rel_err));
}

void test_energy_and_momentum_conservation() {
    const double ecc = 0.3;
    const State s0 = make_leo_satellite(kLeoAltitude, ecc);
    const double r_p = kRadiusEarth + kLeoAltitude;
    const double a = r_p / (1.0 - ecc);
    const double mu = kG * (s0.bodies[0].mass + s0.bodies[1].mass);
    const double T = kepler_period(a, mu);

    const double dt = 10.0;
    const std::size_t steps = static_cast<std::size_t>((50.0 * T) / dt);

    const Integrator methods[] = {Integrator::VelocityVerlet, Integrator::RK4, Integrator::Yoshida4};
    for (Integrator m : methods) {
        State s = s0;
        const double E0 = total_energy(s);
        const Vec3 L0 = angular_momentum(s);
        const double L0_norm = norm(L0);
        double max_dE = 0.0;
        double max_dL = 0.0;

        for (std::size_t i = 0; i < steps; ++i) {
            step(s, dt, m);
            const double dE = std::abs(total_energy(s) - E0) / std::abs(E0);
            const double dL = norm(angular_momentum(s) - L0) / L0_norm;
            if (dE > max_dE) max_dE = dE;
            if (dL > max_dL) max_dL = dL;
        }

        std::cout << "Conservation (50 orbits, e=0.3, dt=10s) [" << integrator_name(m)
                  << "]: max|dE/E0|=" << std::scientific << max_dE
                  << ", max|dL/L0|=" << max_dL << "\n";

        if (m == Integrator::VelocityVerlet) {
            CHECK(max_dE < 1e-4);
            CHECK(max_dL < 1e-11);
        } else if (m == Integrator::RK4) {
            CHECK(max_dE < 1e-5);
            CHECK(max_dL < 1e-5);
        } else if (m == Integrator::Yoshida4) {
            CHECK(max_dE < 1e-8);
            CHECK(max_dL < 1e-11);
        }
    }
}

void test_convergence_order() {
    const State s0 = make_leo_satellite(kLeoAltitude, 0.0);
    const double r0 = norm(s0.bodies[1].pos - s0.bodies[0].pos);
    const double mu = kG * (s0.bodies[0].mass + s0.bodies[1].mass);
    const double omega = std::sqrt(mu / (r0 * r0 * r0));
    const double t_end = 2400.0;  // Exactly divisible by 40, 20, 10, 5 s

    const std::vector<double> dts = {40.0, 20.0, 10.0, 5.0};
    const Vec3 exact_rel{r0 * std::cos(omega * t_end), r0 * std::sin(omega * t_end), 0.0};

    auto measure_order = [&](Integrator m) {
        std::vector<double> errs;
        for (double dt : dts) {
            State s = s0;
            const std::size_t n_steps = static_cast<std::size_t>(std::llround(t_end / dt));
            advance(s, dt, n_steps, m);
            const Vec3 rel = s.bodies[1].pos - s.bodies[0].pos;
            errs.push_back(norm(rel - exact_rel));
        }
        const double slope = fit_log_log_slope(dts, errs);
        std::cout << "Convergence [" << integrator_name(m) << "]: order=" << std::fixed
                  << std::setprecision(3) << slope << " (err@40s=" << std::scientific << errs.front()
                  << " m, err@5s=" << errs.back() << " m)\n";
        return slope;
    };

    const double p_verlet = measure_order(Integrator::VelocityVerlet);
    const double p_rk4 = measure_order(Integrator::RK4);
    const double p_yoshida = measure_order(Integrator::Yoshida4);

    CHECK(p_verlet > 1.9 && p_verlet < 2.1);
    CHECK(p_rk4 > 3.9 && p_rk4 < 4.1);
    CHECK(p_yoshida > 3.9 && p_yoshida < 4.1);
}

void test_hohmann_leo_to_geo() {
    State s = make_leo_satellite(kLeoAltitude, 0.0);
    const double mu = kG * (s.bodies[0].mass + s.bodies[1].mass);
    const double r1 = kRadiusEarth + kLeoAltitude;
    const double r2 = kGeoRadius;

    HohmannMission mission = start_hohmann_mission(s, 1, 0, r2);
    const HohmannPlan analytic = compute_hohmann(r1, r2, mu);

    CHECK(std::abs(mission.plan.dv1 - analytic.dv1) < 1e-6);
    CHECK(std::abs(mission.plan.dv2 - analytic.dv2) < 1e-6);
    CHECK(std::abs(mission.plan.dv_total - analytic.dv_total) < 1e-6);
    CHECK(std::abs(mission.plan.transfer_time - analytic.transfer_time) < 1e-6);

    // Simulate transfer + 2 full GEO orbits
    const double T_geo = kepler_period(r2, mu);
    const double total_time = analytic.transfer_time + 2.0 * T_geo;
    const double dt = 10.0;
    const std::size_t n_steps = static_cast<std::size_t>(std::ceil(total_time / dt));

    for (std::size_t i = 0; i < n_steps; ++i) {
        step_with_hohmann(s, dt, Integrator::Yoshida4, mission);
    }

    CHECK(mission.burn1_done && mission.burn2_done);

    const Vec3 r_rel = s.bodies[1].pos - s.bodies[0].pos;
    const Vec3 v_rel = s.bodies[1].vel - s.bodies[0].vel;
    const double final_r = norm(r_rel);
    const double final_ecc = orbital_eccentricity(r_rel, v_rel, mu);
    const double final_a = semi_major_axis(r_rel, v_rel, mu);
    const double r_err = std::abs(final_r - r2);

    std::cout << "Hohmann LEO->GEO: dv1=" << std::fixed << std::setprecision(3) << analytic.dv1
              << " m/s, dv2=" << analytic.dv2 << " m/s, dv_total=" << analytic.dv_total
              << " m/s, t_transfer=" << analytic.transfer_time << " s, final_r_err="
              << std::scientific << r_err << " m, final_ecc=" << final_ecc << "\n";

    CHECK_MSG(r_err < 1.0, "r_err=" + std::to_string(r_err));
    CHECK_MSG(std::abs(final_a - r2) < 1.0, "a_err=" + std::to_string(std::abs(final_a - r2)));
    CHECK_MSG(final_ecc < 1e-6, "final_ecc=" + std::to_string(final_ecc));
}

void test_earth_moon_and_inner_solar() {
    // Earth-Moon for 28 days
    {
        State s = make_earth_moon();
        const double E0 = total_energy(s);
        const Vec3 L0 = angular_momentum(s);
        const double dt = 600.0;  // 10 minutes
        const std::size_t steps = static_cast<std::size_t>((28.0 * kDaySec) / dt);
        advance(s, dt, steps, Integrator::Yoshida4);
        const double dE = std::abs(total_energy(s) - E0) / std::abs(E0);
        const double dL = norm(angular_momentum(s) - L0) / norm(L0);
        std::cout << "Earth-Moon (28 d, dt=600s, Yoshida4): |dE/E0|=" << std::scientific << dE
                  << ", |dL/L0|=" << dL << "\n";
        CHECK(dE < 1e-9);
        CHECK(dL < 1e-11);
    }

    // Inner solar system for 365.25 days
    {
        State s = make_inner_solar_system();
        const double E0 = total_energy(s);
        const Vec3 L0 = angular_momentum(s);
        const double dt = 3600.0;  // 1 hour
        const std::size_t steps = static_cast<std::size_t>((365.25 * kDaySec) / dt);
        advance(s, dt, steps, Integrator::Yoshida4);
        const double dE = std::abs(total_energy(s) - E0) / std::abs(E0);
        const double dL = norm(angular_momentum(s) - L0) / norm(L0);
        std::cout << "Inner Solar System (1 yr, dt=3600s, Yoshida4): |dE/E0|=" << std::scientific
                  << dE << ", |dL/L0|=" << dL << "\n";
        CHECK(dE < 1e-9);
        CHECK(dL < 1e-11);
    }
}

}  // namespace

int main() {
    test_vec3_math();
    test_kepler_third_law();
    test_energy_and_momentum_conservation();
    test_convergence_order();
    test_hohmann_leo_to_geo();
    test_earth_moon_and_inner_solar();

    std::cout << "\nCompleted " << g_checks << " checks with " << g_failures << " failures.\n";
    return g_failures == 0 ? 0 : 1;
}
