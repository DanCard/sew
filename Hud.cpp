/*
    HUD stands for : Heads‑Up Display.
    It’s a common term for overlay UI elements drawn on top of a scene
    (e.g., FPS, stats, controls) rather than part of the 3D world.

    Purpose: Text overlays and counters that stay fixed on screen.
    Fit here: Hud.cpp manages the on‑screen info actors (FPS, dt, steps, controls).
    Convention: Many real‑time/graphics apps call this layer a HUD.
    If you prefer a different name, good alternatives are:
        Overlay, UIOverlay, OverlayUI, InfoPanel, StatusUI
*/
#include "Hud.h"

#include <vtkRenderer.h>
#include <vtkRenderWindowInteractor.h>
#include <vtkTextActor.h>
#include <vtkTextProperty.h>
#include <vtkTimerLog.h>

#include <sstream>
#include <iomanip>

#include "InteractorStyle.h"
#include <vtkNew.h>

void SetupUI(vtkRenderer *renderer, vtkRenderWindowInteractor *interactor, SimulationContext &ctx)
{
    constexpr int INFO_FONT_SIZE = 18;
    constexpr int HOVER_FONT_SIZE = 48;

    vtkNew<vtkTextActor> hover_text_actor;
    hover_text_actor->GetTextProperty()->SetFontSize(HOVER_FONT_SIZE);
    hover_text_actor->GetTextProperty()->SetColor(1.0, 0.9, 0.2);
    hover_text_actor->GetTextProperty()->BoldOn();
    hover_text_actor->GetTextProperty()->ShadowOn();
    hover_text_actor->SetVisibility(false);
    renderer->AddActor2D(hover_text_actor);

    if (auto *style = KeyPressInteractorStyle::SafeDownCast(interactor->GetInteractorStyle()))
    {
        style->SetHoverTextActor(hover_text_actor);
    }

    vtkNew<vtkTextActor> fps_actor, dt_actor, steps_actor, controls_actor, perf_actor;
    controls_actor->GetTextProperty()->SetFontSize(INFO_FONT_SIZE);
    controls_actor->SetPosition(10, 10);
    dt_actor->GetTextProperty()->SetFontSize(INFO_FONT_SIZE);
    dt_actor->SetPosition(10, 120);
    steps_actor->GetTextProperty()->SetFontSize(INFO_FONT_SIZE);
    steps_actor->SetPosition(10, 140);
    fps_actor->GetTextProperty()->SetFontSize(INFO_FONT_SIZE);
    fps_actor->SetPosition(10, 160);
    perf_actor->GetTextProperty()->SetFontSize(INFO_FONT_SIZE);
    perf_actor->SetPosition(10, 180);

    renderer->AddActor2D(fps_actor);
    renderer->AddActor2D(dt_actor);
    renderer->AddActor2D(steps_actor);
    renderer->AddActor2D(controls_actor);
    renderer->AddActor2D(perf_actor);

    ctx.fps_actor = fps_actor;
    ctx.dt_actor = dt_actor;
    ctx.steps_actor = steps_actor;
    ctx.controls_actor = controls_actor;
    ctx.perf_actor = perf_actor;
}

void updateUI(SimulationContext *ctx)
{
    auto now = std::chrono::steady_clock::now();
    double elapsed = std::chrono::duration_cast<std::chrono::duration<double>>(now - ctx->last_fps_update_time).count();
    ctx->frame_count++;
    if (elapsed >= 1.0)
    {
        double fps = ctx->frame_count / elapsed;
        std::ostringstream fps_stream;
        fps_stream << std::fixed << std::setprecision(1) << fps;
        ctx->fps_actor->SetInput(("FPS: " + fps_stream.str()).c_str());
        ctx->last_fps_update_time = now;
        ctx->frame_count = 0;
    }

    std::ostringstream dt_stream;
    dt_stream << "Time Step: " << std::scientific << std::setprecision(2) << ctx->time_step_duration.load() << " s";
    if (ctx->is_proximity_slowed.load())
    {
        dt_stream << " [PROXIMITY SLOWDOWN]";
    }
    ctx->dt_actor->SetInput(dt_stream.str().c_str());

    long steps = ctx->time_steps_this_frame.exchange(0);
    ctx->steps_actor->SetInput(("Steps/Frame: " + std::to_string(steps)).c_str());

    static long prev_detailed_file_logs = 0;
    long num_detailed_file_logs = ctx->num_detailed_file_logs - prev_detailed_file_logs;
    prev_detailed_file_logs = ctx->num_detailed_file_logs;

    // constexpr long MAX_DETAILED_LOGS = 10000;
    // if (ctx->num_detailed_file_logs > MAX_DETAILED_LOGS)
    // {
    //     ctx->run_physics_calc_thread = false;
    //     throw std::runtime_error("Exceeded 10k detailed logs; exiting simulation.");
    // }

    if (ctx->perf_actor)
    {
        ctx->perf_actor->SetInput(("Num detailed logs: " + std::to_string(num_detailed_file_logs)).c_str());
    }

    std::string dyn_log_status = ctx->dynamic_logging_enabled ? "ON" : "OFF";
    std::string vec_detail_status = ctx->log_vector_details_to_console ? "ON" : "OFF";
    std::string prox_slowdown_status = ctx->proximity_slowdown_enabled ? "ON" : "OFF";
    std::string controls_text =
        "Controls: P, G, Z, S(separate), O(orbit), L(DynLog:" + dyn_log_status + "), D(Vec:" + vec_detail_status + "), X(ProxSlow:" + prox_slowdown_status + "), Up/Down(dt), '['/']'(LogInt)\n"
                                                                                                                                                             "\n"
                                                                                                                                                             "Force Arrows: Total (white), Electric (lime green), Dipole+Moving-charge (yellow), Dipole-only (pink), Lorentz (red)\n"
                                                                                                                                                             "              Electron-force (orange), Proton-force (blue)";
    ctx->controls_actor->SetInput(controls_text.c_str());

    ctx->timer_log->StopTimer();
}
