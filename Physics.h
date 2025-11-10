#pragma once

#include <utility>

#include "Types.h"

std::pair<double, double> calculateTotalElectronEnergy(const SimulationContext &ctx);
void logParticleState(SimulationContext &ctx, int current_log_interval_ms);
void physics_calc_thread(SimulationContext *ctx);
