#include "Tail.h"
#include "ActorFactory.h"

#include <vtkActor.h>
#include <vtkProperty.h>
#include <vtkRenderer.h>

void updateParticleTails(SimulationContext *ctx, Particle &p, const Vec3 &scaled_pos, int particle_idx)
{
    constexpr int MAX_TAIL_LENGTH = 128;
    bool should_update_tail = false;
    if (p.tail_actors.empty())
    {
        should_update_tail = true;
    }
    else
    {
        double last_pos[3];
        p.tail_actors.front()->GetPosition(last_pos);
        Vec3 last_pos_vec = {last_pos[0], last_pos[1], last_pos[2]};
        constexpr double TAIL_UPDATE_DISTANCE_SQ = 0.0001;
        if (magnitude_sq(scaled_pos - last_pos_vec) > TAIL_UPDATE_DISTANCE_SQ)
        {
            should_update_tail = true;
        }
    }

    if (should_update_tail)
    {
        if (p.tail_actors.size() >= MAX_TAIL_LENGTH)
        {
            ctx->renderer->RemoveActor(p.tail_actors.back());
            p.tail_actors.pop_back();
        }
        constexpr double TAIL_ACTOR_RADIUS = 0.001;
        bool two_tone = (p.type == PROTON);
        vtkSmartPointer<vtkActor> tail_sphere = createParticleActor(p.color, TAIL_ACTOR_RADIUS, Vec3{0.0, 1.0, 0.0}, two_tone);
        TagParticleIndex(tail_sphere, particle_idx);
        tail_sphere->SetPosition(scaled_pos[0], scaled_pos[1], scaled_pos[2]);
        ctx->renderer->AddActor(tail_sphere);
        p.tail_actors.push_front(tail_sphere);
    }

    for (size_t j = 0; j < p.tail_actors.size(); ++j)
    {
        constexpr double TAIL_BASE_OPACITY = 0.75;
        double opacity = TAIL_BASE_OPACITY * (1.0 - static_cast<double>(j) / MAX_TAIL_LENGTH);
        p.tail_actors[j]->GetProperty()->SetOpacity(opacity);
    }
}
