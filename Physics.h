#pragma once

#include <cmath>
#include <utility>

#include "Constants.h"
#include "SimContext.h"
#include "Vector.h"

inline double calcRelativisticKineticEnergy(const Vec3& momentum, double mass) {
  double p_len_sq = magnitude_sq(momentum);
  double rest_energy = mass * C * C;
  double total_rel_energy = std::sqrt(p_len_sq * C * C + rest_energy * rest_energy);
  return total_rel_energy - rest_energy;
}

inline std::pair<double, double> calculateTotalElectronEnergy(const SimContext& ctx);
void physics_calc_thread(SimContext* ctx);
