#pragma once

#include "Types.h"

void updateParticleTails(SimulationContext *ctx, Particle &p, const Vec3 &scaled_pos, int particle_idx,
                         double distance_scale);
