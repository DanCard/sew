#include "RenderLoop.h"

#include <vtkImageData.h>
#include <vtkNew.h>
#include <vtkObject.h>
#include <vtkRenderWindow.h>
#include <vtkRenderer.h>
#include <vtkTimerLog.h>
#include <vtkWindowToImageFilter.h>

#include <algorithm>
#include <chrono>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <memory>

#include "Constants.h"
#include "Hud.h"
#include "IOManager.h"
#include "PBOScreenshotCapture.h"
#include "Physics.h"
#include "Rendering.h"
#include "Screenshot.h"

// Global PBO capture instance (created on first use)
static std::unique_ptr<PBOScreenshotCapture> g_pbo_capture;

void handlePeriodicScreenshot(SimContext *ctx) {
  if (!ctx->render_window || !ctx->io_manager) {
    return;
  }

  auto now = std::chrono::steady_clock::now();
  auto elapsed = std::chrono::duration_cast<std::chrono::milliseconds>(now - ctx->last_screenshot_time).count();
  int screenshot_interval = ctx->screenshot_interval_ms.load();
  int effective_interval = screenshot_interval;

  // Throttle screenshots during the initial scene settle period so fewer captures occur in the first few seconds.
  constexpr double SCREENSHOT_WARMUP_SECONDS = 8.0;
  constexpr double SCREENSHOT_WARMUP_MAX_SCALE = 3.0;  // At t=0 capture every 3× the interval, tapering to 1× by 8s.
  if (ctx->start_time != std::chrono::steady_clock::time_point{}) {
    double seconds_since_start = std::chrono::duration<double>(now - ctx->start_time).count();
    if (seconds_since_start < SCREENSHOT_WARMUP_SECONDS) {
      double normalized = 1.0 - (seconds_since_start / SCREENSHOT_WARMUP_SECONDS);
      normalized = std::clamp(normalized, 0.0, 1.0);
      double scale = 1.0 + normalized * (SCREENSHOT_WARMUP_MAX_SCALE - 1.0);
      int scaled_interval = static_cast<int>(screenshot_interval * scale);
      effective_interval = std::max(scaled_interval, screenshot_interval);
    }
  }

  // When the camera zooms into a pair, capture rapid sequences for debugging (20 fps snapshots).
  constexpr int PROXIMITY_SCREENSHOT_INTERVAL_MS = 50;
  if (ctx->proximity_camera_active) {
    effective_interval = std::min(effective_interval, PROXIMITY_SCREENSHOT_INTERVAL_MS);
  }

  // PBO-based asynchronous capture path
  if (ctx->use_pbo_capture.load()) {
    // Initialize PBO capture on first use
    if (!g_pbo_capture) {
      int *size = ctx->render_window->GetSize();
      g_pbo_capture = std::make_unique<PBOScreenshotCapture>(size[0], size[1]);

      if (!g_pbo_capture->isInitialized()) {
        std::cerr << "Failed to initialize PBO capture. Falling back to synchronous mode." << std::endl;
        ctx->use_pbo_capture = false;
        g_pbo_capture.reset();
        return;
      }

      std::cout << "PBO screenshot capture initialized successfully" << std::endl;
    }

    // Initiate async capture every frame (returns immediately)
    if (elapsed >= effective_interval) {
      g_pbo_capture->initiateCapture(ctx->render_window);
      ctx->last_screenshot_time = now;
    }

    // Try to retrieve completed captures (non-blocking)
    // This may return nullptr if no capture is ready yet
    vtkSmartPointer<vtkImageData> completedImage = g_pbo_capture->tryRetrieveCompletedCapture();
    if (completedImage) {
      // Pass to IOManager for async PNG encoding/writing
      ctx->io_manager->request_periodic_screenshot(completedImage);
    }
  }
  // Traditional synchronous capture path (fallback)
  else {
    if (elapsed >= effective_interval) {
      vtkNew<vtkWindowToImageFilter> windowToImageFilter;
      windowToImageFilter->SetInput(ctx->render_window);
      windowToImageFilter->SetScale(1);
      windowToImageFilter->SetInputBufferTypeToRGB();
      windowToImageFilter->ReadFrontBufferOff();
      windowToImageFilter->Update();

      // The output of the filter is transient. We must make a deep copy
      // before passing it to the other thread.
      vtkNew<vtkImageData> imageData;
      imageData->DeepCopy(windowToImageFilter->GetOutput());

      ctx->io_manager->request_periodic_screenshot(imageData.Get());
      ctx->last_screenshot_time = now;
    }
  }
}

void handleErrorScreenshot(SimContext *ctx) {
  if (ctx->should_save_error_screenshot.load()) {
    if (ctx->render_window) {
      std::cout << "\nPhysics thread requested error screenshot. Saving now..." << std::endl;
      saveScreenshot(ctx->render_window, *ctx);
      std::cout << "Error screenshot saved. Exiting application." << std::endl;
    }
    // Exit the application
    std::exit(1);
  }
}

void handlePeriodicLogging(SimContext *ctx) {
  // Normally set to now, but since we want it to log on first loop subtract a 100 seconds.
  static auto last_periodic_log_time = std::chrono::steady_clock::now() - std::chrono::seconds(100);

  auto now = std::chrono::steady_clock::now();
  constexpr double FAST_INTERVAL_RATIO = 0.05;  // 500ms when close (500ms = 10000ms * 0.05)

  double base_log_interval_ms = ctx->base_log_interval_ms.load();
  if (base_log_interval_ms < FASTEST_LOG_INTERVAL_MS) {
    base_log_interval_ms = FASTEST_LOG_INTERVAL_MS;
  }

  double fast_log_interval_ms = base_log_interval_ms * FAST_INTERVAL_RATIO;
  if (fast_log_interval_ms < FASTEST_LOG_INTERVAL_MS) {
    fast_log_interval_ms = FASTEST_LOG_INTERVAL_MS;
  }

  double current_log_interval_ms = base_log_interval_ms;

  if (ctx->dynamic_logging_enabled) {
    double min_dist_sq = ctx->min_particle_dist_sq.load();
    if (min_dist_sq <= EXTRA_LOGGING_PROXIMITY_THRESHOLD_SQ) {
      // Extra / fast logging when we are close.
      current_log_interval_ms = fast_log_interval_ms;
    } else if (min_dist_sq >= NO_EXTRA_LOGGING_SAFE_DISTANCE_SQ) {
      current_log_interval_ms = base_log_interval_ms;
    } else {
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

  ctx->current_log_interval_ms = static_cast<int>(current_log_interval_ms);

  if (std::chrono::duration_cast<std::chrono::milliseconds>(now - last_periodic_log_time).count() >=
      current_log_interval_ms) {
    ctx->io_manager->request_periodic_logging();
    last_periodic_log_time = now;
  }
}

void vtkTimerCallback(vtkObject *, unsigned long, void *client_data, void *) {
  auto *ctx = static_cast<SimContext *>(client_data);

  // Check for error screenshot request first (high priority)
  handleErrorScreenshot(ctx);

  ctx->timer_log->StartTimer();
  updateParticleActors(ctx);
  UpdateCameraOrbit(ctx->renderer, *ctx);
  UpdateProximityCameraFocus(*ctx);
  updateUI(ctx);
  ctx->renderer->GetRenderWindow()->Render();
  handlePeriodicLogging(ctx);
  handlePeriodicScreenshot(ctx);
}
