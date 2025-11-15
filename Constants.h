// Physical and simulation constants
#pragma once

#include <cstddef>

constexpr double E_CHARGE = 1.60217663e-19;
constexpr double M_ELECTRON = 9.1093837e-31;
constexpr double M_PROTON = 1.67262192e-27;
constexpr double K_COULOMB = 8.98755179e9;
constexpr double PI = 3.14159265358979323846;
constexpr double K_MAGNETIC = 1e-7;  // mu_0 / (4 * PI)
// constexpr double BOHR_MAGNETON = 9.274e-24; // J/T
constexpr double BOHR_MAGNETON = 8e-25;      // J/T  Just wondering.
constexpr double PARTICLE_MAGNETON = 8e-25;  // J/T .  Hack!  Simulation doesn't work at higher magnetic fields. :(
// constexpr double PROTON_MAGNETIC_MOMENT = 1.410570560e-26;  // J/T
constexpr double PROTON_MAGNETIC_MOMENT = 8e-25;  // J/T
constexpr double C = 299792458.0;                           // m/s

// Lorentz force calculations are always included in the simulation.
// Set to 0 if you need to compute magnetic dipole orientation in the physics thread instead of the render thread.
#define CALCULATE_MAGNET_DIR_IN_RENDER_THREAD 1

// Set to 1 to enable render performance profiling (logs to logs/render-profile.log every 2 seconds)
#define ENABLE_RENDER_PROFILING 0

constexpr double F_ELECTRON = 1.235674E20;                         // Hz
constexpr double F_PROTON = F_ELECTRON * (M_PROTON / M_ELECTRON);  // Hz
constexpr double DEFAULT_TIME_STEP = 1e-29;                        // seconds
constexpr double SLOW_TIME_STEP = DEFAULT_TIME_STEP * 0.1;         // Reduced timestep when particles are very close
constexpr double EXTRA_LOGGING_PROXIMITY_THRESHOLD_SQ = 1e-14 * 1e-14;  // m^2
constexpr double ESCAPE_VEL_LOG_THRESHOLD = 2e-14;  // m - Distance threshold for escape velocity logging
constexpr double NO_EXTRA_LOGGING_SAFE_DISTANCE_SQ = ESCAPE_VEL_LOG_THRESHOLD * ESCAPE_VEL_LOG_THRESHOLD;  // m^2

constexpr bool USE_HALF_WAVE_PHASE_OFFSETS = true;  // When true, seed particle phases at 0 or π instead of random.

constexpr int DEFAULT_LOG_INTERVAL_MS = 2000;
constexpr double FASTEST_LOG_INTERVAL_MS = 100.0;  // Shortest duration between interval logs (max frequency = 10 Hz)

constexpr size_t MAX_CACHED_PARTICLES = 16;  // Max particle count supported by interaction cache logging
