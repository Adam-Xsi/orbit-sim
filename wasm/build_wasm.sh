#!/usr/bin/env bash
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT_DIR"

em++ -std=c++20 -O3 -Wall -Wextra -Wpedantic -Werror \
  -Iinclude \
  wasm/orbit_wasm.cpp \
  src/integrator.cpp \
  src/diagnostics.cpp \
  src/scenarios.cpp \
  -sMODULARIZE=1 \
  -sEXPORT_ES6=1 \
  -sENVIRONMENT=web \
  -sALLOW_MEMORY_GROWTH=1 \
  -sEXPORTED_FUNCTIONS='["_malloc","_free","_sim_init","_sim_set_integrator","_sim_trigger_hohmann","_sim_step","_sim_body_count","_sim_get_body_pos","_sim_get_time","_sim_get_altitude_km","_sim_get_speed_km_s","_sim_get_energy_drift","_sim_get_angmom_drift","_sim_get_hohmann_state","_sim_get_hohmann_dv1","_sim_get_hohmann_dv2","_sim_get_hohmann_transfer_s","_sim_get_hohmann_eta_s"]' \
  -sEXPORTED_RUNTIME_METHODS='["HEAPF64"]' \
  -o docs/orbit_sim.js

ls -lh docs/orbit_sim.js docs/orbit_sim.wasm
