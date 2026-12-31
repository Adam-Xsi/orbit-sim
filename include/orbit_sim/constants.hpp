#pragma once

namespace orbit_sim {

inline constexpr double kPi = 3.14159265358979323846;
inline constexpr double kTwoPi = 2.0 * kPi;

// CODATA 2018 gravitational constant [m^3 kg^-1 s^-2]
inline constexpr double kG = 6.67430e-11;

// Earth parameters (WGS-84 / IAU)
inline constexpr double kMuEarth = 3.986004418e14;      // [m^3 / s^2]
inline constexpr double kMassEarth = kMuEarth / kG;     // [kg]
inline constexpr double kRadiusEarth = 6.378137e6;      // [m]
inline constexpr double kLeoAltitude = 500.0e3;         // [m]
inline constexpr double kGeoRadius = 42.16417e6;        // [m] (~35,786 km altitude)

// Moon parameters
inline constexpr double kMassMoon = 7.342e22;           // [kg]
inline constexpr double kRadiusMoon = 1.7374e6;         // [m]
inline constexpr double kEarthMoonSemiMajor = 3.844e8;  // [m]
inline constexpr double kEarthMoonEcc = 0.0549;

// Solar system parameters
inline constexpr double kMuSun = 1.32712440018e20;      // [m^3 / s^2]
inline constexpr double kMassSun = kMuSun / kG;         // [kg]
inline constexpr double kRadiusSun = 6.9634e8;          // [m]
inline constexpr double kAU = 1.495978707e11;           // [m]

inline constexpr double kMassMercury = 3.3011e23;       // [kg]
inline constexpr double kMassVenus = 4.8675e24;         // [kg]
inline constexpr double kMassMars = 6.4171e23;          // [kg]

inline constexpr double kDaySec = 86400.0;

}  // namespace orbit_sim
