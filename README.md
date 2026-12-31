# orbit-sim

[![CI](https://github.com/Adam-Xsi/orbit-sim/actions/workflows/ci.yml/badge.svg)](https://github.com/Adam-Xsi/orbit-sim/actions/workflows/ci.yml)
[![Live Demo](https://img.shields.io/badge/demo-WebAssembly%203D-002FA7)](https://adam-xsi.github.io/orbit-sim/)

A dependency-free C++20 orbital mechanics and N-body simulation engine with symplectic integrators, analytic verification tests, a CSV CLI runner, and an interactive WebAssembly + Three.js 3D viewer.

**[Open the live 3D viewer](https://adam-xsi.github.io/orbit-sim/)**

This repository extends the numerical integration work in [physics-playground](https://github.com/Adam-Xsi/physics-playground) from Python to C++20 and 3D gravitational dynamics.

## What is inside

- **Integrators** (fixed-step, dependency-free C++20):
  - **Velocity Verlet** (2nd-order symplectic kick-drift-kick): preserves angular momentum to machine precision and keeps energy bounded over long horizons.
  - **Yoshida 4** (4th-order symplectic): high accuracy with bounded energy error and exact angular momentum conservation.
  - **RK4** (4th-order Runge-Kutta): accurate over short intervals, included to contrast non-symplectic secular energy drift.
- **Scenarios**:
  - 500 km Low Earth Orbit (LEO) two-body Kepler benchmark
  - LEO (500 km) to GEO (35,786 km) two-burn Hohmann transfer
  - Earth-Moon barycentric elliptical orbit (`e = 0.0549`)
  - Inner Solar System 5-body N-body simulation (Sun, Mercury, Venus, Earth, Mars)
- **WebAssembly 3D Viewer** (`/docs`): compiles the exact C++20 core via Emscripten (`27 KB` `.wasm`) and renders Earth, Moon, satellite trajectories, and live LEO -> GEO Hohmann transfers in Three.js.

## Quick start

### Native C++20 build and tests

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
ctest --test-dir build --output-on-failure
```

### Debug build with AddressSanitizer + UBSan

```bash
cmake -S . -B build-san -DCMAKE_BUILD_TYPE=Debug -DORBIT_SIM_SANITIZERS=ON
cmake --build build-san --parallel
ctest --test-dir build-san --output-on-failure
```

### CLI runner and benchmarks

```bash
# Run the full physics benchmark suite
./build/orbit_sim_cli --scenario benchmark

# Export a LEO -> GEO Hohmann transfer trajectory to CSV
./build/orbit_sim_cli --scenario hohmann --integrator yoshida4 --dt 10 --out hohmann.csv
```

### WebAssembly build (Emscripten)

```bash
./wasm/build_wasm.sh
python3 -m http.server 8000 --directory docs
```

## Verification results

All numbers below are produced directly by `./build/orbit_sim_cli --scenario benchmark` (double-precision SI units).

### Energy and angular momentum conservation

Eccentric Earth-satellite orbit (`e = 0.3`, perigee altitude `500 km`), integrated for **50 orbits** at fixed step `dt = 10 s` (`48,466` steps):

| Integrator | Order | Symplectic | Max `|dE / E0|` | Final `dE / |E0|` | Max `|dL / L0|` |
| --- | --- | --- | --- | --- | --- |
| Velocity Verlet | 2 | Yes | `2.284e-05` | `+1.139e-08` | `2.041e-14` |
| RK4 | 4 | No | `1.031e-09` | `-9.047e-10` | `2.496e-10` |
| Yoshida 4 | 4 | Yes | `1.908e-09` | `+1.956e-14` | `2.670e-14` |

Velocity Verlet and Yoshida 4 preserve angular momentum to `~2e-14` and exhibit zero secular energy drift; RK4 loses energy monotonically over time.

### Convergence order

Global position error on a circular 500 km LEO at `t = 2400 s` across step sizes `dt = 40, 20, 10, 5 s` (OLS log-log slope):

| Integrator | Position error at `dt = 40 s` | Position error at `dt = 5 s` | Measured order | Expected order |
| --- | --- | --- | --- | --- |
| Velocity Verlet | `1.084e+04 m` | `1.695e+02 m` | `2.00` | `2` |
| RK4 | `1.555e+00 m` | `3.572e-04 m` | `4.03` | `4` |
| Yoshida 4 | `5.101e+01 m` | `1.250e-02 m` | `4.00` | `4` |

### Kepler third law and Hohmann transfer

- **Kepler 3rd law (500 km circular LEO, 10 orbits, Yoshida 4, `dt = 5 s`)**:
  - Analytic period: `5676.978029 s`
  - Measured period: `5676.978033 s` (relative error `7.426e-10`)
- **Hohmann transfer (500 km LEO -> 35,786 km GEO, Yoshida 4, `dt = 10 s`)**:
  - Analytic `dv1`: `2369.788 m/s`
  - Analytic `dv2`: `1446.256 m/s`
  - Total `dv`: `3816.045 m/s`
  - Transfer half-period: `19106.992 s` (`5.307 h`)
  - Post-insertion GEO radius error (after 2 full GEO orbits): `0.157 m` (`final_ecc = 8.783e-09`)
- **Multi-body conservation (Yoshida 4)**:
  - Earth-Moon (28 days, `dt = 600 s`): `|dE / E0| = 1.918e-14`, `|dL / L0| = 1.213e-14`
  - Inner Solar System (365.25 days, `dt = 3600 s`): `|dE / E0| = 1.411e-12`, `|dL / L0| = 1.251e-14`

## Repository layout

```text
include/orbit_sim/   C++20 headers (vec3, constants, body, integrator, diagnostics, scenarios)
src/                 Core implementation and orbit_sim_cli
tests/               CTest physics verification suite (27 checks)
wasm/                Emscripten C++20 bridge and build script
docs/                Static GitHub Pages 3D viewer (Three.js + compiled WASM)
```

## License

MIT License. See [LICENSE](LICENSE).
