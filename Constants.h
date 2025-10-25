// Physical and simulation constants
#pragma once

constexpr double E_CHARGE = 1.60217663e-19;
constexpr double M_ELECTRON = 9.1093837e-31;
constexpr double M_PROTON = 1.67262192e-27;
constexpr double K_COULOMB = 8.98755179e9;
constexpr double PI = 3.14159265358979323846;
constexpr double K_MAGNETIC = 1e-7;            // mu_0 / (4 * PI)
constexpr double BOHR_MAGNETON = 9.274e-24;    // J/T
constexpr double PARTICLE_MAGNETON = 6e-24;    // J/T
constexpr double NUCLEAR_MAGNETON = 5.051e-27; // J/T
constexpr double SPEED_OF_LIGHT = 299792458.0; // m/s

// Lorentz force calculations are always included in the simulation.
// Set to 0 if you need to compute magnetic dipole orientation in the physics thread instead of the render thread.
#define CALCULATE_MAGNET_DIR_IN_RENDER_THREAD 1

constexpr double F_ELECTRON = 1.235674E20;                                                        // Hz
constexpr double F_PROTON = F_ELECTRON * (M_PROTON / M_ELECTRON);                                 // Hz
constexpr double DEFAULT_TIME_STEP = 1e-28;                                                       // seconds
constexpr double SLOW_TIME_STEP = DEFAULT_TIME_STEP * 0.1;                                        // Reduced timestep when particles are very close
constexpr double EXTRA_LOGGING_PROXIMITY_THRESHOLD_SQ = 2e-29;                                    // m^2
constexpr double NO_EXTRA_LOGGING_SAFE_DISTANCE_SQ = EXTRA_LOGGING_PROXIMITY_THRESHOLD_SQ * 64.0; // m^2

constexpr bool USE_HALF_WAVE_PHASE_OFFSETS = true; // When true, seed particle phases at 0 or π instead of any value.

constexpr int DEFAULT_LOG_INTERVAL_S = 10;
constexpr int DEFAULT_LOG_INTERVAL_MS = DEFAULT_LOG_INTERVAL_S * 1000.0;
