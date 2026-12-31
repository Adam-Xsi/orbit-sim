#include <cctype>
#include <cerrno>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>
#include <string_view>
#include <vector>

#include "orbit_sim/constants.hpp"
#include "orbit_sim/diagnostics.hpp"
#include "orbit_sim/integrator.hpp"
#include "orbit_sim/scenarios.hpp"

using namespace orbit_sim;

namespace {

void print_usage() {
    std::cout
        << "orbit_sim_cli - C++20 orbital mechanics and N-body simulator\n"
        << "Usage:\n"
        << "  orbit_sim_cli --scenario <leo|earth-moon|inner-solar|hohmann|benchmark>\n"
        << "                [--integrator <rk4|verlet|yoshida4>]\n"
        << "                [--dt <seconds>] [--duration <seconds>]\n"
        << "                [--stride <steps>] [--out <file.csv>]\n";
}


[[noreturn]] void fail(const std::string& message) {
    std::cerr << "Error: " << message << "\n";
    std::exit(2);
}

// The whole string must be a finite number, no leading spaces or trailing characters.
double parse_number(std::string_view flag, const char* value) {
    const std::string text(value);
    char* end = nullptr;
    errno = 0;
    double out = 0.0;
    if (!text.empty() && !std::isspace(static_cast<unsigned char>(text[0]))) {
        out = std::strtod(text.c_str(), &end);
    }
    if (text.empty() || end != text.c_str() + text.size() || errno == ERANGE || !std::isfinite(out)) {
        fail("invalid value for " + std::string(flag) + ": \"" + text + "\" (expected a finite number)");
    }
    return out;
}

double parse_positive(std::string_view flag, const char* value) {
    const double out = parse_number(flag, value);
    if (out <= 0.0) {
        fail(std::string(flag) + " must be greater than 0, got \"" + value + "\"");
    }
    return out;
}

std::size_t parse_stride(const char* value) {
    const std::string text(value);
    char* end = nullptr;
    errno = 0;
    unsigned long long out = 0;
    if (!text.empty() && std::isdigit(static_cast<unsigned char>(text[0]))) {
        out = std::strtoull(text.c_str(), &end, 10);
    }
    if (text.empty() || end != text.c_str() + text.size() || errno == ERANGE ||
        out > std::numeric_limits<std::size_t>::max()) {
        fail("invalid value for --stride: \"" + text + "\" (expected a positive integer)");
    }
    if (out == 0) {
        fail("--stride must be greater than 0, got \"" + text + "\"");
    }
    return static_cast<std::size_t>(out);
}

Integrator parse_integrator(std::string_view name) {
    if (name == "rk4") return Integrator::RK4;
    if (name == "verlet") return Integrator::VelocityVerlet;
    if (name == "yoshida4") return Integrator::Yoshida4;
    std::cerr << "Unknown integrator: " << name << "\n";
    std::exit(2);
}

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

int run_benchmark() {
    std::cout << "=== orbit-sim benchmark (real computed numbers) ===\n\n";

    // 1. Integrator energy & angular momentum drift (50 orbits, e = 0.3, dt = 10 s)
    {
        const double ecc = 0.3;
        const State s0 = make_leo_satellite(kLeoAltitude, ecc);
        const double r_p = kRadiusEarth + kLeoAltitude;
        const double a = r_p / (1.0 - ecc);
        const double mu = kG * (s0.bodies[0].mass + s0.bodies[1].mass);
        const double T = kepler_period(a, mu);
        const double dt = 10.0;
        const std::size_t steps = static_cast<std::size_t>((50.0 * T) / dt);

        std::cout << "[1] Energy & angular momentum drift (50 orbits, e=0.3, dt=10 s, steps=" << steps << ")\n";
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
            const double final_dE = (total_energy(s) - E0) / std::abs(E0);
            std::cout << "  " << std::left << std::setw(10) << integrator_name(m)
                      << " max|dE/E0|=" << std::scientific << std::setprecision(3) << max_dE
                      << " final(dE/|E0|)=" << std::showpos << final_dE << std::noshowpos
                      << " max|dL/L0|=" << max_dL << "\n";
        }
        std::cout << "\n";
    }

    // 2. Convergence order on circular 500 km LEO (t = 2400 s, dt = 40, 20, 10, 5 s)
    {
        const State s0 = make_leo_satellite(kLeoAltitude, 0.0);
        const double r0 = norm(s0.bodies[1].pos - s0.bodies[0].pos);
        const double mu = kG * (s0.bodies[0].mass + s0.bodies[1].mass);
        const double omega = std::sqrt(mu / (r0 * r0 * r0));
        const double t_end = 2400.0;
        const std::vector<double> dts = {40.0, 20.0, 10.0, 5.0};
        const Vec3 exact_rel{r0 * std::cos(omega * t_end), r0 * std::sin(omega * t_end), 0.0};

        std::cout << "[2] Convergence order (500 km circular LEO, t=2400 s, dt=40..5 s)\n";
        const Integrator methods[] = {Integrator::VelocityVerlet, Integrator::RK4, Integrator::Yoshida4};
        for (Integrator m : methods) {
            std::vector<double> errs;
            for (double dt : dts) {
                State s = s0;
                const std::size_t n_steps = static_cast<std::size_t>(std::llround(t_end / dt));
                advance(s, dt, n_steps, m);
                errs.push_back(norm((s.bodies[1].pos - s.bodies[0].pos) - exact_rel));
            }
            const double slope = fit_log_log_slope(dts, errs);
            std::cout << "  " << std::left << std::setw(10) << integrator_name(m)
                      << " err@40s=" << std::scientific << std::setprecision(3) << errs.front() << " m"
                      << " err@5s=" << errs.back() << " m"
                      << " order=" << std::fixed << std::setprecision(2) << slope << "\n";
        }
        std::cout << "\n";
    }

    // 3. Kepler 3rd law period (500 km LEO, 10 orbits, Yoshida4, dt = 5 s)
    {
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
        const double T_measured = crossings.back() / static_cast<double>(target_orbits);
        const double rel_err = std::abs(T_measured - T_analytic) / T_analytic;
        std::cout << "[3] Kepler 3rd law (500 km LEO, 10 orbits, Yoshida4 dt=5 s)\n"
                  << "  T_analytic=" << std::fixed << std::setprecision(6) << T_analytic << " s\n"
                  << "  T_measured=" << T_measured << " s\n"
                  << "  rel_err=" << std::scientific << std::setprecision(3) << rel_err << "\n\n";
    }

    // 4. Hohmann transfer LEO (500 km) -> GEO (35,786 km)
    {
        State s = make_leo_satellite(kLeoAltitude, 0.0);
        const double mu = kG * (s.bodies[0].mass + s.bodies[1].mass);
        const double r1 = kRadiusEarth + kLeoAltitude;
        const double r2 = kGeoRadius;
        HohmannMission mission = start_hohmann_mission(s, 1, 0, r2);
        const HohmannPlan analytic = compute_hohmann(r1, r2, mu);
        const double T_geo = kepler_period(r2, mu);
        const double total_time = analytic.transfer_time + 2.0 * T_geo;
        const double dt = 10.0;
        const std::size_t n_steps = static_cast<std::size_t>(std::ceil(total_time / dt));
        for (std::size_t i = 0; i < n_steps; ++i) {
            step_with_hohmann(s, dt, Integrator::Yoshida4, mission);
        }
        const Vec3 r_rel = s.bodies[1].pos - s.bodies[0].pos;
        const Vec3 v_rel = s.bodies[1].vel - s.bodies[0].vel;
        const double final_r = norm(r_rel);
        const double final_ecc = orbital_eccentricity(r_rel, v_rel, mu);

        std::cout << "[4] Hohmann transfer LEO (500 km) -> GEO (35,786 km)\n"
                  << "  dv1=" << std::fixed << std::setprecision(3) << analytic.dv1 << " m/s\n"
                  << "  dv2=" << analytic.dv2 << " m/s\n"
                  << "  dv_total=" << analytic.dv_total << " m/s\n"
                  << "  transfer_time=" << analytic.transfer_time << " s ("
                  << std::setprecision(3) << analytic.transfer_time / 3600.0 << " h)\n"
                  << "  final_r_err=" << std::scientific << std::setprecision(3) << std::abs(final_r - r2) << " m\n"
                  << "  final_ecc=" << final_ecc << "\n\n";
    }

    // 5. Multi-body systems
    {
        State em = make_earth_moon();
        const double E0_em = total_energy(em);
        const Vec3 L0_em = angular_momentum(em);
        advance(em, 600.0, static_cast<std::size_t>((28.0 * kDaySec) / 600.0), Integrator::Yoshida4);
        const double dE_em = std::abs(total_energy(em) - E0_em) / std::abs(E0_em);
        const double dL_em = norm(angular_momentum(em) - L0_em) / norm(L0_em);

        State sol = make_inner_solar_system();
        const double E0_sol = total_energy(sol);
        const Vec3 L0_sol = angular_momentum(sol);
        advance(sol, 3600.0, static_cast<std::size_t>((365.25 * kDaySec) / 3600.0), Integrator::Yoshida4);
        const double dE_sol = std::abs(total_energy(sol) - E0_sol) / std::abs(E0_sol);
        const double dL_sol = norm(angular_momentum(sol) - L0_sol) / norm(L0_sol);

        std::cout << "[5] Multi-body conservation (Yoshida 4)\n"
                  << "  Earth-Moon (28 d, dt=600 s):         |dE/E0|=" << std::scientific << std::setprecision(3)
                  << dE_em << ", |dL/L0|=" << dL_em << "\n"
                  << "  Inner Solar System (1 yr, dt=3600 s): |dE/E0|=" << dE_sol << ", |dL/L0|=" << dL_sol << "\n";
    }

    return 0;
}

}  // namespace

int main(int argc, char** argv) {
    std::string scenario = "leo";
    Integrator method = Integrator::Yoshida4;
    double dt = -1.0;
    double duration = -1.0;
    std::size_t stride = 10;
    std::string out_path;

    for (int i = 1; i < argc; ++i) {
        const std::string_view arg = argv[i];
        if (arg == "-h" || arg == "--help") {
            print_usage();
            return 0;
        } else if (arg == "--scenario" && i + 1 < argc) {
            scenario = argv[++i];
        } else if (arg == "--integrator" && i + 1 < argc) {
            method = parse_integrator(argv[++i]);
        } else if (arg == "--dt" && i + 1 < argc) {
            dt = parse_positive("--dt", argv[++i]);
        } else if (arg == "--duration" && i + 1 < argc) {
            duration = parse_positive("--duration", argv[++i]);
        } else if (arg == "--stride" && i + 1 < argc) {
            stride = parse_stride(argv[++i]);
        } else if (arg == "--out" && i + 1 < argc) {
            out_path = argv[++i];
        } else {
            std::cerr << "Unknown or incomplete argument: " << arg << "\n";
            print_usage();
            return 2;
        }
    }

    if (scenario == "benchmark") {
        return run_benchmark();
    }

    State state;
    HohmannMission mission;
    bool use_hohmann = false;

    if (scenario == "leo") {
        state = make_leo_satellite(kLeoAltitude, 0.0);
        if (dt <= 0.0) dt = 5.0;
        if (duration <= 0.0) duration = 5677.0;
    } else if (scenario == "earth-moon") {
        state = make_earth_moon();
        if (dt <= 0.0) dt = 600.0;
        if (duration <= 0.0) duration = 28.0 * kDaySec;
    } else if (scenario == "inner-solar") {
        state = make_inner_solar_system();
        if (dt <= 0.0) dt = 3600.0;
        if (duration <= 0.0) duration = 365.25 * kDaySec;
    } else if (scenario == "hohmann") {
        state = make_leo_satellite(kLeoAltitude, 0.0);
        mission = start_hohmann_mission(state, 1, 0, kGeoRadius);
        use_hohmann = true;
        if (dt <= 0.0) dt = 10.0;
        if (duration <= 0.0) duration = mission.plan.transfer_time + 86400.0;
    } else {
        std::cerr << "Unknown scenario: " << scenario << "\n";
        return 2;
    }

    std::ofstream csv;
    if (!out_path.empty()) {
        csv.open(out_path);
        if (!csv) {
            std::cerr << "Failed to open output file: " << out_path << "\n";
            return 1;
        }
        csv << "time_s,body,x_m,y_m,z_m,vx_m_s,vy_m_s,vz_m_s,rel_energy_drift\n";
    }

    const double E0 = total_energy(state);
    const Vec3 L0 = angular_momentum(state);
    const std::size_t total_steps = static_cast<std::size_t>(std::ceil(duration / dt));
    double max_dE = 0.0;

    auto write_rows = [&](const State& st, double dE) {
        if (!csv.is_open()) return;
        csv << std::scientific << std::setprecision(9);
        for (const auto& b : st.bodies) {
            csv << st.time << "," << b.name << ","
                << b.pos.x << "," << b.pos.y << "," << b.pos.z << ","
                << b.vel.x << "," << b.vel.y << "," << b.vel.z << ","
                << dE << "\n";
        }
    };

    write_rows(state, 0.0);

    for (std::size_t i = 1; i <= total_steps; ++i) {
        if (use_hohmann) {
            step_with_hohmann(state, dt, method, mission);
        } else {
            step(state, dt, method);
        }
        const double dE = (total_energy(state) - E0) / std::abs(E0);
        if (!use_hohmann && std::abs(dE) > max_dE) {
            max_dE = std::abs(dE);
        }
        if (stride > 0 && (i % stride == 0 || i == total_steps)) {
            write_rows(state, dE);
        }
    }

    const double dL = norm(angular_momentum(state) - L0) / norm(L0);
    std::cout << "Scenario: " << scenario << " | Integrator: " << integrator_name(method)
              << " | dt=" << dt << " s | steps=" << total_steps << "\n";
    if (use_hohmann) {
        const double final_r = norm(state.bodies[1].pos - state.bodies[0].pos);
        std::cout << "Hohmann dv1=" << std::fixed << std::setprecision(3) << mission.plan.dv1
                  << " m/s, dv2=" << mission.plan.dv2 << " m/s, final_alt="
                  << (final_r - kRadiusEarth) / 1000.0 << " km\n";
    } else {
        std::cout << "max|dE/E0|=" << std::scientific << std::setprecision(3) << max_dE
                  << " | |dL/L0|=" << dL << "\n";
    }
    if (!out_path.empty()) {
        std::cout << "Wrote CSV: " << out_path << "\n";
    }
    return 0;
}
