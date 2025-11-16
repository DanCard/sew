// Simulation-wide context and state
#pragma once

#include <atomic>
#include <chrono>
#include <string>
#include <vector>

#include "Constants.h"
#include "Particles.h"
#include "Vector.h"

// Forward declarations
class vtkRenderer;
class vtkRenderWindow;
class vtkTextActor;
class vtkTimerLog;
class IOManager;

struct SimContext {
  std::vector<Particle> particles;
  std::atomic<bool> run_physics_calc_thread{true};  // When false simulation ends.
  std::atomic<double> time_step_duration{DEFAULT_TIME_STEP};
  std::atomic<double> baseline_time_step{DEFAULT_TIME_STEP};  // User's preferred timestep (before proximity adjustment)
  double simulation_time = 0.0;
  std::atomic<long> n_time_steps{0};            // Total number of time steps.  For logging and or debug.
  std::atomic<long> time_steps_this_frame{0};   // For logging and or debug.
  std::atomic<long> num_detailed_file_logs{0};  // Number of times we emitted detailed magnetic logging.
  long num_intermittent_logs{0};                // Number of times intermittent (periodic) logging occurred.
  std::atomic<bool> dynamic_logging_enabled{false};
  // Used when we want extra logging if particles are close
  std::atomic<double> min_particle_dist_sq{0.0};
  // When particles are close we lower delta time to lower simulation error
  std::atomic<size_t> closest_particle_idx1{0};
  // Simulation error occurs because of huge forces and particles moving fast.
  std::atomic<size_t> closest_particle_idx2{0};
  std::atomic<bool> is_proximity_slowed{false};         // True when timestep is reduced due to particle proximity
  std::atomic<bool> proximity_slowdown_enabled{false};  // Enable/disable proximity-based timestep adjustment
  std::atomic<double> base_log_interval_ms{DEFAULT_LOG_INTERVAL_MS};
  std::atomic<int> current_log_interval_ms{DEFAULT_LOG_INTERVAL_MS};
  std::atomic<bool> show_source_force_lines{false};
  std::atomic<bool> should_save_error_screenshot{false};  // Set by physics thread when hitting error condition
  std::atomic<bool> request_interval_log{false};          // Set by physics thread to trigger immediate interval log
  double sum_of_proton_charges;                           // Equals: num_electrons * E_CHARGE;

  // VTK UI state
  vtkRenderer* renderer = nullptr;
  vtkRenderWindow* render_window = nullptr;
  vtkTextActor* fps_actor = nullptr;
  vtkTextActor* dt_actor = nullptr;
  vtkTextActor* steps_actor = nullptr;
  vtkTextActor* controls_actor = nullptr;
  vtkTextActor* perf_actor = nullptr;
  vtkTextActor* intermittent_log_actor = nullptr;
  vtkTimerLog* timer_log = nullptr;
  IOManager* io_manager = nullptr;

  // Screenshot session
  std::string screenshot_session_dir;
  std::atomic<int> screenshot_counter{0};
  // Default 1000ms (1 second), switches to faster when anomalies detected
  std::atomic<int> screenshot_interval_ms{1000};
  std::atomic<bool> use_pbo_capture{true};  // PBO-based async screenshot capture enabled by default
  bool has_initial_camera_pose = false;
  Vec3 initial_camera_position{0.0, 0.0, 0.0};
  Vec3 initial_camera_focal_point{0.0, 0.0, 0.0};
  Vec3 initial_camera_view_up{0.0, 1.0, 0.0};
  std::chrono::steady_clock::time_point start_time = std::chrono::steady_clock::time_point{};
  std::chrono::steady_clock::time_point last_fps_update_time;
  std::chrono::steady_clock::time_point last_screenshot_time;
  int frame_count = 0;

  // Camera orbit animation state
  bool camera_orbit_active = false;
  std::chrono::steady_clock::time_point orbit_start_time;
  double orbit_duration_seconds = 10.0;
  Vec3 orbit_start_position{0.0, 0.0, 0.0};
  Vec3 orbit_focal_point{0.0, 0.0, 0.0};
  Vec3 orbit_view_up{0.0, 1.0, 0.0};
  // Auto-focus camera state when proximity slowdown is active
  std::atomic<bool> proximity_camera_enabled{false};  // Toggle with 'a' key
  bool proximity_camera_active = false;
  Vec3 proximity_camera_restore_position{0.0, 0.0, 0.0};
  Vec3 proximity_camera_restore_focal{0.0, 0.0, 0.0};
  Vec3 proximity_camera_restore_view_up{0.0, 1.0, 0.0};
  Vec3 proximity_camera_view_dir{0.0, 0.0, 1.0};
  double proximity_camera_restore_distance = 1.0;
  Vec3 proximity_camera_smoothed_position{0.0, 0.0, 0.0};
  Vec3 proximity_camera_smoothed_focal{0.0, 0.0, 0.0};
};

// Global context (defined in main.cpp)
extern SimContext g_ctx;
