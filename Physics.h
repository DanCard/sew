#pragma once

#include <utility>

#include "Types.h"

std::pair<double, double> calculateTotalElectronEnergy(const SimContext &ctx);
void physics_calc_thread(SimContext *ctx);
