#include "InteractorStyle.h"
#include "ActorFactory.h"
#include "Rendering.h"

#include <vtkObjectFactory.h>
#include <vtkPropPicker.h>
#include <vtkRenderer.h>
#include <vtkRenderWindow.h>
#include <vtkRenderWindowInteractor.h>
#include <vtkTextActor.h>

#include <sstream>

vtkStandardNewMacro(KeyPressInteractorStyle);

void KeyPressInteractorStyle::SetContext(SimulationContext *ctx) { this->context = ctx; }
void KeyPressInteractorStyle::SetHoverTextActor(vtkTextActor *actor) { this->HoverTextActor = actor; }

namespace
{
    void printKeyboardShortcuts()
    {
        std::ostringstream out;
        out << "\n>>> Keyboard Shortcuts <<<\n"
            << "  ?             : Print this list\n"
            << "  Up / +        : Increase time-step duration\n"
            << "  Down / -      : Decrease time-step duration\n"
            << "  p             : Redirect furthest escaping particle toward origin\n"
            << "  z             : Zero velocity of furthest escaping particle\n"
            << "  s             : Separate closest electron pair by doubling distance\n"
            << "  m             : Flip magnetic dipole for particle under cursor\n"
            << "  Ctrl+r        : Redirect particle under cursor toward origin\n"
            << "  f             : Toggle source force arrows\n"
            << "  l             : Toggle dynamic periodic logging\n"
            << "  [             : Shorten log interval\n"
            << "  ]             : Lengthen log interval\n"
            << "  o             : Orbit camera around scene (10 second circle)\n"
            << "  Home          : Reset camera to initial view\n"
            << "  Ctrl+Shift+f  : Toggle force detail logging\n"
            << "  Ctrl+Shift+c  : Toggle Coulomb detail logging\n"
            << "  Ctrl+Shift+e  : Toggle energy detail logging\n";
        std::cout << out.str() << std::flush;
    }
} // namespace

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
    constexpr double TIME_STEP_ADJUST_FACTOR = 2;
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
        if (context->is_proximity_slowed.load())
        {
            std::cout << "⚠ Timestep increase ignored - currently in PROXIMITY SLOWDOWN mode (particles too close)\n"
                      << std::flush;
        }
        double new_timestep = context->time_step_duration * TIME_STEP_ADJUST_FACTOR;
        context->time_step_duration = new_timestep;
        context->baseline_time_step = new_timestep; // Update baseline so proximity adjustment works relative to this
    }
    else if (key == "Down" || key == "minus")
    {
        if (context->is_proximity_slowed.load())
        {
            std::cout << "⚠ Timestep decrease ignored - currently in PROXIMITY SLOWDOWN mode (particles too close)\n"
                      << std::flush;
        }
        double new_timestep = context->time_step_duration / TIME_STEP_ADJUST_FACTOR;
        context->time_step_duration = new_timestep;
        context->baseline_time_step = new_timestep; // Update baseline so proximity adjustment works relative to this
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
    else if (key == "s" && !this->Interactor->GetControlKey() && !this->Interactor->GetShiftKey())
    {
        // Find the electron closest to another particle and double the separation
        int closest_electron_idx = -1;
        int nearest_to_electron_idx = -1;
        double min_dist_sq = std::numeric_limits<double>::max();

        for (size_t i = 0; i < context->particles.size(); ++i)
        {
            if (context->particles[i].type != ELECTRON)
                continue;

            for (size_t j = 0; j < context->particles.size(); ++j)
            {
                if (i == j)
                    continue;
                double dist_sq = magnitude_sq(context->particles[i].pos - context->particles[j].pos);
                if (dist_sq < min_dist_sq)
                {
                    min_dist_sq = dist_sq;
                    closest_electron_idx = i;
                    nearest_to_electron_idx = j;
                }
            }
        }

        if (closest_electron_idx != -1 && nearest_to_electron_idx != -1)
        {
            Particle &electron = context->particles[closest_electron_idx];
            Particle &nearest = context->particles[nearest_to_electron_idx];

            double original_dist = std::sqrt(min_dist_sq);
            Vec3 direction = normalize(electron.pos - nearest.pos);

            // Move electron to double the distance from nearest particle
            electron.pos = nearest.pos + direction * (original_dist * 2.0);

            std::string e_label = "E" + std::to_string(closest_electron_idx);
            std::string n_label = nearest.type_str + std::to_string(nearest_to_electron_idx);

            std::cout << "\n>>> SEPARATED " << e_label << " from " << n_label
                      << ": " << std::scientific << std::setprecision(2) << original_dist << " m ("
                      << std::fixed << std::setprecision(1) << (original_dist * 1e15) << " fm)"
                      << " → " << std::scientific << std::setprecision(2) << (original_dist * 2.0) << " m ("
                      << std::fixed << std::setprecision(1) << (original_dist * 2.0 * 1e15) << " fm) <<<\n"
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
            std::cout << ">>> MAGNETIC DIPOLE FLIPPED FOR " << label << " <<<\n"
                      << std::flush;
        }
        else
        {
            std::cout << ">>> No particle under cursor to flip magnetic dipole <<<\n"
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
    else if (key == "d")
    {
        bool enabled = !context->log_vector_details_to_console.load();
        context->log_vector_details_to_console = enabled;
        std::cout << "\n>>> CONSOLE VECTOR DETAILS " << (enabled ? "ENABLED" : "DISABLED") << " <<<\n"
                  << std::flush;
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
    else if (key == "Home")
    {
        if (context->renderer)
        {
            RestoreInitialCameraPose(context->renderer, *context);
            if (auto *render_window = context->renderer->GetRenderWindow())
            {
                render_window->Render();
            }
            std::cout << ">>> CAMERA RESET TO INITIAL VIEW <<<\n"
                      << std::flush;
        }
    }
    else if (key == "o")
    {
        if (context->renderer)
        {
            StartCameraOrbit(*context);
            std::cout << "\n>>> CAMERA ORBIT STARTED (10 second full circle) <<<\n"
                      << std::flush;
        }
        else
        {
            std::cout << ">>> Camera orbit requires renderer <<<\n"
                      << std::flush;
        }
    }
    else if (key == "r" && this->Interactor->GetControlKey() && !this->Interactor->GetShiftKey())
    {
        int particle_idx = pickParticleUnderCursor();
        if (particle_idx != -1)
        {
            Particle &p = context->particles[particle_idx];
            double speed = magnitude(p.vel);
            Vec3 direction_to_origin = normalize(Vec3{0.0, 0.0, 0.0} - p.pos);
            if (!std::isfinite(magnitude_sq(direction_to_origin)) || magnitude_sq(direction_to_origin) < 1e-20)
            {
                direction_to_origin = {0.0, 0.0, 0.0};
            }
            p.vel = direction_to_origin * speed;
            std::string label = (p.type == ELECTRON ? "E" : "P") + std::to_string(particle_idx);
            std::cout << "\n>>> PARTICLE " << label << " REDIRECTED TOWARD ORIGIN <<<\n"
                      << std::flush;
        }
        else
        {
            std::cout << ">>> No particle under cursor to redirect <<<\n"
                      << std::flush;
        }
    }
    else if (key == "question" || (key == "slash" && this->Interactor->GetShiftKey()))
    {
        printKeyboardShortcuts();
    }
    vtkInteractorStyleTrackballCamera::OnKeyPress();
}
