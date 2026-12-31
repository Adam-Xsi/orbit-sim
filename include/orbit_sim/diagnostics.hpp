#pragma once

#include "orbit_sim/body.hpp"

namespace orbit_sim {

struct HohmannPlan {
    double r1 = 0.0;             // Initial circular orbit radius [m]
    double r2 = 0.0;             // Target circular orbit radius [m]
    double v_c1 = 0.0;           // Initial circular speed [m/s]
    double v_c2 = 0.0;           // Target circular speed [m/s]
    double dv1 = 0.0;            // First burn delta-v [m/s]
    double dv2 = 0.0;            // Second burn delta-v [m/s]
    double dv_total = 0.0;       // Total delta-v [m/s]
    double a_transfer = 0.0;     // Transfer ellipse semi-major axis [m]
    double transfer_time = 0.0;  // Half-period of transfer ellipse [s]
};

double kinetic_energy(const State& state);
double potential_energy(const State& state);
double total_energy(const State& state);
Vec3 angular_momentum(const State& state);
Vec3 center_of_mass(const State& state);

double kepler_period(double semi_major_axis, double mu);
double circular_speed(double radius, double mu);
double specific_orbital_energy(const Vec3& r, const Vec3& v, double mu);
double semi_major_axis(const Vec3& r, const Vec3& v, double mu);
double orbital_eccentricity(const Vec3& r, const Vec3& v, double mu);

HohmannPlan compute_hohmann(double r1, double r2, double mu);

}  // namespace orbit_sim
