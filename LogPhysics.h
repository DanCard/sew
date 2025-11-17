#pragma once

#include "Particles.h"
#include "SimContext.h"
#include "Vector.h"

void intervalLogging(SimContext& ctx, int current_log_interval_ms);

// Below is for per time step detail logging.
struct ParticleInteraction {  // Stores pairwise interaction data between two particles for logging.
  Particle* me;
  Particle* ot;       // Other particle
  size_t idx1, idx2;  // Same as me->index and ot->index
  double dist;
  Vec3 e_force_vec;
  Vec3 dip_dip_f_vec;
  Vec3 dipole_moving_charge_force;
  Vec3 B_total_from_ot_at_me;
};

void initializeInteractionCache(SimContext& ctx);
ParticleInteraction* updateInteraction(size_t i, size_t j, double dist_len_safe,
                                       const Vec3& e_force_vec);
void maybeLogPairDetails(SimContext* ctx, ParticleInteraction interaction[2]);
void resetDetailedLogState();

// Above is for per time step detail logging.

void logEnergyClamp(SimContext& ctx, const Particle& pa, double total_energy_before_clamp, double kinetic_energy,
                    double potential_energy, const Vec3& old_vel);

void logRingEvent(size_t ring_idx, const std::string& message);
