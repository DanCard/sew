#pragma once

#include <utility>

#include "Types.h"

std::pair<double, double> calculateTotalElectronEnergy(const SimContext &ctx);
void logParticleState(SimContext &ctx, int current_log_interval_ms);
void physics_calc_thread(SimContext *ctx);
