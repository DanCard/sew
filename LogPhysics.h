#pragma once

#include <string>

#include "Types.h"
#include "Vector.h"

struct ParticleForceResult {
  Vec3 lorentz_f;
  Vec3 total_f_vec;
  double total_f_len;
};

struct ForcePairings {
  Particle *me;
  Particle *ot;       // Other particle
  size_t idx1, idx2;  // Same as me->index and ot->index
  double dist;
  Vec3 e_force_vec;
  Vec3 dip_dip_f_vec;
  Vec3 dipole_moving_charge_force;
  Vec3 B_total_from_ot_at_me;
};

// Escape velocity statistics for a particle pair
struct EscapeVelocityStats {
  double v_relative;    // Relative velocity magnitude (m/s)
  double KE_rel;        // Relativistic kinetic energy of relative motion (J)
  double PE_eff;        // Effective potential energy F·r (J)
  double energy_ratio;  // KE/PE ratio
  bool moving_apart;    // True if particles are moving away from each other
  bool can_escape;      // True if KE >= PE AND moving apart
};

// Physics helper functions (shared between physics and logging)
double calcRelativisticKineticEnergy(const Vec3 &momentum, double mass);
float calcAngularMomentumInPlanckUnits(const Vec3 &momentum, const Vec3 &position);
EscapeVelocityStats calcEscapeVelocityStats(const Particle &p1, const Particle &p2, double distance, double force_mag);

// Main interval logging function - logs particle state periodically
void intervalLogging(SimContext &ctx, int current_log_interval_ms);

// Detailed logging helpers for close encounters
ForcePairings *initAndGetForcePairings(size_t i, size_t j, Particle &p1, Particle &p2, double dist_len_safe,
                                       const Vec3 &e_force_vec);
void maybeLogPairDetails(SimContext *ctx, ForcePairings fp[2]);
void resetDetailedLogState();

// Write to the detailed physics log file
void writePhysicsDetailedLog(const std::string &text, SimContext &ctx);

// Write to per-particle log files
void writePerParticleLog(const std::string &line, const Particle &particle);
void writePerParticleDetailLog(const std::string &line, const Particle &particle);

// Log energy clamping events
void logEnergyClamp(SimContext &ctx, const Particle &pa, double total_energy_before_clamp,
                    double kinetic_energy, double potential_energy, const Vec3 &old_vel);
