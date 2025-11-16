#pragma once

#include "Particles.h"
#include "SimContext.h"

void updateParticleTails(SimContext *ctx, Particle &p, const Vec3 &scaled_pos, int particle_idx,
                         double distance_scale);
