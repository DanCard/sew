#pragma once

#include "Types.h"
#include "Vector.h"

void intervalLogging(SimContext& ctx, int current_log_interval_ms);

// Below is for per time step detail logging.

struct ForcePairForLog {
  Particle* me;
  Particle* ot;       // Other particle
  size_t idx1, idx2;  // Same as me->index and ot->index
  double dist;
  Vec3 e_force_vec;
  Vec3 dip_dip_f_vec;
  Vec3 dipole_moving_charge_force;
  Vec3 B_total_from_ot_at_me;
};

ForcePairForLog* initAndGetForcePairings(size_t i, size_t j, Particle& p1, Particle& p2, double dist_len_safe,
                                         const Vec3& e_force_vec);
void maybeLogPairDetails(SimContext* ctx, ForcePairForLog fp[2]);
void resetDetailedLogState();

// Above is for per time step detail logging.

void logEnergyClamp(SimContext& ctx, const Particle& pa, double total_energy_before_clamp, double kinetic_energy,
                    double potential_energy, const Vec3& old_vel);
