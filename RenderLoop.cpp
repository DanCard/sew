#include "RenderLoop.h"
#include "Physics.h"
#include "Constants.h"
#include "Hud.h"
#include "Screenshot.h"

#include <vtkObject.h>
#include <vtkTimerLog.h>
#include <vtkRenderer.h>
#include <vtkRenderWindow.h>

#include <chrono>
#include <algorithm>
#include <iostream>
#include <iomanip>
#include <cstdlib>

#include "Rendering.h"

void handlePeriodicScreenshot(SimulationContext *ctx)
{
    constexpr int SCREENSHOT_INTERVAL_SECONDS = 10;

    auto now = std::chrono::steady_clock::now();
    auto elapsed = std::chrono::duration_cast<std::chrono::seconds>(now - ctx->last_screenshot_time).count();

    if (elapsed >= SCREENSHOT_INTERVAL_SECONDS)
    {
        if (ctx->render_window)
        {
            auto frame_start = std::chrono::steady_clock::now();
            saveScreenshot(ctx->render_window, "interval");
            auto frame_end = std::chrono::steady_clock::now();

            auto frame_impact_ms = std::chrono::duration<double, std::milli>(frame_end - frame_start).count();
            std::cout << "Screenshot frame impact: " << std::fixed << std::setprecision(2)
                      << frame_impact_ms << "ms (render loop blocked)" << std::endl;

            ctx->last_screenshot_time = now;
        }
    }
}

void handleErrorScreenshot(SimulationContext *ctx)
{
    if (ctx->should_save_error_screenshot.load())
    {
        if (ctx->render_window)
        {
            std::cout << "\nPhysics thread requested error screenshot. Saving now..." << std::endl;
            saveScreenshot(ctx->render_window, "error");
            std::cout << "Error screenshot saved. Exiting application." << std::endl;
        }
        // Exit the application
        std::exit(1);
    }
}

void handlePeriodicLogging(SimulationContext *ctx)
{
    // Normally set to now, but since we want it to log on first loop subtract a 100 seconds.
    static auto last_periodic_log_time = std::chrono::steady_clock::now() - std::chrono::seconds(100);

    auto now = std::chrono::steady_clock::now();
    constexpr double FAST_INTERVAL_RATIO = 0.05; // 500ms when close (500ms = 10000ms * 0.05)
    constexpr double MIN_LOG_INTERVAL_MS = 200.0;

    double base_log_interval_ms = ctx->base_log_interval_ms.load();
    if (base_log_interval_ms < MIN_LOG_INTERVAL_MS)
    {
        base_log_interval_ms = MIN_LOG_INTERVAL_MS;
    }

    double fast_log_interval_ms = base_log_interval_ms * FAST_INTERVAL_RATIO;
    if (fast_log_interval_ms < MIN_LOG_INTERVAL_MS)
    {
        fast_log_interval_ms = MIN_LOG_INTERVAL_MS;
    }

    double current_log_interval_ms = base_log_interval_ms;

    if (ctx->dynamic_logging_enabled)
    {
        double min_dist_sq = ctx->min_particle_dist_sq.load();
        if (min_dist_sq <= EXTRA_LOGGING_PROXIMITY_THRESHOLD_SQ)
        {
            // Extra / fast logging when we are close.
            current_log_interval_ms = fast_log_interval_ms;
        }
        else if (min_dist_sq >= NO_EXTRA_LOGGING_SAFE_DISTANCE_SQ)
        {
            current_log_interval_ms = base_log_interval_ms;
        }
        else
        {
            double log_min_dist = std::log(EXTRA_LOGGING_PROXIMITY_THRESHOLD_SQ);
            double log_max_dist = std::log(NO_EXTRA_LOGGING_SAFE_DISTANCE_SQ);
            double clamped_dist_sq = std::max(min_dist_sq, EXTRA_LOGGING_PROXIMITY_THRESHOLD_SQ);
            double log_curr_dist = std::log(clamped_dist_sq);
            double alpha = (log_curr_dist - log_min_dist) / (log_max_dist - log_min_dist);
            double log_fast_interval = std::log(fast_log_interval_ms);
            double log_normal_interval = std::log(base_log_interval_ms);
            double log_current_interval = log_fast_interval + alpha * (log_normal_interval - log_fast_interval);
            current_log_interval_ms = std::exp(log_current_interval);
        }
    }

    if (std::chrono::duration_cast<std::chrono::milliseconds>(now - last_periodic_log_time).count() >= current_log_interval_ms)
    {
        logParticleState(*ctx, static_cast<int>(current_log_interval_ms));
        last_periodic_log_time = now;
    }
}

void vtkTimerCallback(vtkObject *, unsigned long, void *client_data, void *)
{
    auto *ctx = static_cast<SimulationContext *>(client_data);

    // Check for error screenshot request first (high priority)
    handleErrorScreenshot(ctx);

    ctx->timer_log->StartTimer();
    updateParticleActors(ctx);
    UpdateCameraOrbit(ctx->renderer, *ctx);
    updateUI(ctx);
    ctx->renderer->GetRenderWindow()->Render();
    handlePeriodicLogging(ctx);
    handlePeriodicScreenshot(ctx);
}
