#include "InteractorStyle.h"
#include "ActorFactory.h"

#include <vtkObjectFactory.h>
#include <vtkPropPicker.h>
#include <vtkRenderer.h>
#include <vtkRenderWindowInteractor.h>
#include <vtkTextActor.h>

vtkStandardNewMacro(KeyPressInteractorStyle);

void KeyPressInteractorStyle::SetContext(SimulationContext *ctx) { this->context = ctx; }
void KeyPressInteractorStyle::SetHoverTextActor(vtkTextActor *actor) { this->HoverTextActor = actor; }

void KeyPressInteractorStyle::OnMouseMove()
{
    if (!this->HoverTextActor || !this->context)
    {
        vtkInteractorStyleTrackballCamera::OnMouseMove();
        return;
    }
    vtkRenderWindowInteractor *iren = this->Interactor;
    vtkRenderer *renderer = this->GetCurrentRenderer();
    if (!renderer)
    {
        vtkInteractorStyleTrackballCamera::OnMouseMove();
        return;
    }
    int eventPos[2];
    iren->GetEventPosition(eventPos);
    vtkNew<vtkPropPicker> picker;
    if (picker->Pick(eventPos[0], eventPos[1], 0, renderer))
    {
        vtkActor *pickedActor = picker->GetActor();
        int particle_idx = ReadParticleIndex(pickedActor);
        if (particle_idx != -1)
        {
            const auto &p = context->particles[particle_idx];
            std::string label = (p.type == ELECTRON ? "E" : "P") + std::to_string(particle_idx);
            this->HoverTextActor->SetInput(label.c_str());
            this->HoverTextActor->SetPosition(eventPos[0] + 15, eventPos[1] + 15);
            this->HoverTextActor->SetVisibility(true);
        }
        else
        {
            this->HoverTextActor->SetVisibility(false);
        }
    }
    else
    {
        this->HoverTextActor->SetVisibility(false);
    }
    vtkInteractorStyleTrackballCamera::OnMouseMove();
}

int KeyPressInteractorStyle::find_furthest_moving_away()
{
    double max_dist_sq = -1.0;
    int furthest_idx = -1;
    for (size_t i = 0; i < context->particles.size(); ++i)
    {
        const auto &p = context->particles[i];
        double dot_product = dot(p.pos, p.vel);
        if (dot_product > 0)
        {
            double dist_sq = magnitude_sq(p.pos);
            if (dist_sq > max_dist_sq)
            {
                max_dist_sq = dist_sq;
                furthest_idx = static_cast<int>(i);
            }
        }
    }
    if (furthest_idx < 0)
    {
        std::cout << "\t No particles moving away from origin\t" << std::flush;
    }
    return furthest_idx;
}

int KeyPressInteractorStyle::pickParticleUnderCursor()
{
    if (!this->context)
        return -1;

    vtkRenderer *renderer = this->GetCurrentRenderer();
    vtkRenderWindowInteractor *iren = this->Interactor;
    if (!renderer || !iren)
        return -1;

    int eventPos[2];
    iren->GetEventPosition(eventPos);
    vtkNew<vtkPropPicker> picker;
    if (!picker->Pick(eventPos[0], eventPos[1], 0, renderer))
        return -1;

    vtkActor *pickedActor = picker->GetActor();
    if (!pickedActor)
        return -1;

    return ReadParticleIndex(pickedActor);
}

void KeyPressInteractorStyle::flipMagneticDipole(Particle &particle) const
{
    Vec3 dir = particle.magnet_dir;
    double mag_sq = magnitude_sq(dir);
    if (!std::isfinite(mag_sq) || mag_sq < 1e-12)
    {
        dir = {0.0, 1.0, 0.0};
        mag_sq = 1.0;
    }
    double inv_mag = 1.0 / std::sqrt(mag_sq);
    particle.magnet_dir = (dir * inv_mag) * -1.0;
}

void KeyPressInteractorStyle::OnKeyPress()
{
    constexpr double TIME_STEP_ADJUST_FACTOR = 1.5;
    constexpr double LOG_INTERVAL_ADJUST_FACTOR = 1.25;
    constexpr double MIN_LOG_INTERVAL_MS = 200.0;
    constexpr double MAX_LOG_INTERVAL_MS = 120.0 * 1000.0;
    if (!context)
    {
        vtkInteractorStyleTrackballCamera::OnKeyPress();
        return;
    }
    std::string key = this->Interactor->GetKeySym();
    if (key == "Up" || key == "equal" || key == "plus")
    {
        context->time_step_duration = context->time_step_duration * TIME_STEP_ADJUST_FACTOR;
    }
    else if (key == "Down" || key == "minus")
    {
        context->time_step_duration = context->time_step_duration / TIME_STEP_ADJUST_FACTOR;
    }
    else if (key == "p") // Point it to the origin.  Redirect it to origin.
    {
        int furthest_idx = find_furthest_moving_away();
        if (furthest_idx != -1)
        {
            Particle &p = context->particles[furthest_idx];
            Vec3 old_vel = p.vel;
            double speed = magnitude(p.vel);
            Vec3 direction_to_origin = normalize(Vec3{0, 0, 0} - p.pos);
            p.vel = direction_to_origin * speed;
            std::cout << "\n>>> REDIRECTED FURTHEST PARTICLE moving away " << furthest_idx << " TOWARDS ORIGIN ."
                      << " Was: " << old_vel << "  Now: " << p.vel << "\n"
                      << std::flush;
        }
    }
    else if (key == "z")
    {
        int furthest_idx = find_furthest_moving_away();
        if (furthest_idx != -1)
        {
            Particle &p = context->particles[furthest_idx];
            double vel_mag = magnitude(p.vel);
            p.vel = {0.0, 0.0, 0.0};
            std::cout << "\n>>> VELOCITY ZEROED FOR FURTHEST PARTICLE " << furthest_idx
                      << " THAT WAS MOVING AWAY FROM ORIGIN .  Was: " << vel_mag << "\n"
                      << std::flush;
        }
    }
    else if (key == "m" && !this->Interactor->GetControlKey() && !this->Interactor->GetShiftKey())
    {
        int particle_idx = pickParticleUnderCursor();
        if (particle_idx != -1)
        {
            Particle &p = context->particles[particle_idx];
            flipMagneticDipole(p);
            std::string label = (p.type == ELECTRON ? "E" : "P") + std::to_string(particle_idx);
            std::cout << "\n>>> MAGNETIC DIPOLE FLIPPED FOR " << label << " <<<\n"
                      << std::flush;
        }
        else
        {
            std::cout << "\n>>> No particle under cursor to flip magnetic dipole <<<\n"
                      << std::flush;
        }
    }
    else if (key == "f" && !this->Interactor->GetControlKey() && !this->Interactor->GetShiftKey())
    {
        bool enabled = !context->show_source_force_arrows.load();
        context->show_source_force_arrows = enabled;
        std::cout << "\n>>> Electron/proton force arrows " << (enabled ? "ENABLED" : "DISABLED") << " <<<\n"
                  << std::flush;
    }
    else if (key == "l")
    {
        bool is_enabled = !context->dynamic_logging_enabled.load();
        context->dynamic_logging_enabled = is_enabled;
        if (is_enabled)
        {
            std::cout << "\n>>> DYNAMIC PERIODIC LOGGING ENABLED <<<\n"
                      << std::flush;
        }
        else
        {
            std::cout << "\n>>> DYNAMIC PERIODIC LOGGING DISABLED <<<\n"
                      << std::flush;
        }
    }
    else if (key == "bracketleft")
    {
        double interval_ms = context->base_log_interval_ms.load();
        interval_ms /= LOG_INTERVAL_ADJUST_FACTOR;
        if (interval_ms < MIN_LOG_INTERVAL_MS)
        {
            interval_ms = MIN_LOG_INTERVAL_MS;
        }
        context->base_log_interval_ms.store(interval_ms);
        std::cout << "\n>>> LOGGING INTERVAL DECREASED TO " << static_cast<int>(interval_ms)
                  << " ms <<<\n"
                  << std::flush;
    }
    else if (key == "bracketright")
    {
        double interval_ms = context->base_log_interval_ms.load();
        interval_ms *= LOG_INTERVAL_ADJUST_FACTOR;
        if (interval_ms > MAX_LOG_INTERVAL_MS)
        {
            interval_ms = MAX_LOG_INTERVAL_MS;
        }
        context->base_log_interval_ms.store(interval_ms);
        std::cout << "\n>>> LOGGING INTERVAL INCREASED TO " << static_cast<int>(interval_ms)
                  << " ms <<<\n"
                  << std::flush;
    }
    else if (key == "f" && this->Interactor->GetControlKey() && this->Interactor->GetShiftKey())
    {
        bool enabled = !context->log_force_details.load();
        context->log_force_details = enabled;
        std::cout << "\n>>> Force details logging " << (enabled ? "ENABLED" : "DISABLED") << " <<<\n"
                  << std::flush;
    }
    else if (key == "c" && this->Interactor->GetControlKey() && this->Interactor->GetShiftKey())
    {
        bool enabled = !context->log_coulomb_details.load();
        context->log_coulomb_details = enabled;
        std::cout << "\n>>> COULOMB FORCE LOGGING " << (enabled ? "ENABLED" : "DISABLED") << " <<<\n"
                  << std::flush;
    }
    else if (key == "e" && this->Interactor->GetControlKey() && this->Interactor->GetShiftKey())
    {
        bool enabled = !context->log_energy_details.load();
        context->log_energy_details = enabled;
        std::cout << "\n>>> ENERGY DETAIL LOGGING " << (enabled ? "ENABLED" : "DISABLED") << " <<<\n"
                  << std::flush;
    }
    vtkInteractorStyleTrackballCamera::OnKeyPress();
}
