// Central types for the simulation
#pragma once

#include <vtkActor.h>
#include <vtkLODActor.h>
#include <vtkSmartPointer.h>
#include <vtkTransform.h>

#include <atomic>
#include <chrono>
#include <deque>
#include <vector>

class vtkActor;
class vtkLODActor;
class vtkBillboardTextActor3D;
class vtkRenderer;
class vtkRenderWindow;
class vtkTextActor;
class vtkTimerLog;
class IOManager;

class vtkTransform;

#include "Constants.h"
#include "Vector.h"

enum ParticleType { ELECTRON, PROTON };

struct Particle {
  size_t index;
  ParticleType type;
  std::string type_str;
  std::string short_name;  // Example: E5
  Vec3 pos{0, 0, 0};
  Vec3 prev_pos{0, 0, 0};
  Vec3 vel{0, 0, 0};
  Vec3 momentum{0, 0, 0};  // Relativistic momentum p = γmv
  Vec3 total_force{0, 0, 0};
  Vec3 e_force{0, 0, 0};  // Electric force.
  Vec3 e_force_from_elctrns{0, 0,
                            0};  // Only used for visualization / debug.  Doesn't affect the physics of the simulation.
  Vec3 e_force_from_protons{0, 0, 0};  // Only used for visualization / debug.
  Vec3 electric_force_log{0, 0, 0};
  Vec3 dipole_with_moving_charge_forces{
      0, 0, 0};  // Forces involving magnetic dipole moment (dipole-dipole + dipole-moving_charge).
  Vec3 dipole_with_moving_charge_forces_log{
      0, 0,
      0};  // Can't use the regular dipole_with_moving_charge_forces because that one gets zero'd out during calcs.
  Vec3 dipole_dipole_force{0, 0, 0};
  // This one only gets set with correct values, not zero'd.
  // If use direct one, then will often visualize zero vector or partial zero vector.
  Vec3 dipole_dipole_force_log{0, 0, 0};
  Vec3 lorentz_force{0, 0, 0};  // Magnetic force caused by moving charges.
  Vec3 lorentz_force_log{0, 0, 0};

  Vec3 e_f_from_elctrns_for_vis{0, 0, 0};
  Vec3 e_f_from_protons_for_vis{0, 0, 0};
  Vec3 B_field{0, 0, 0};
  Vec3 B_field_log{0, 0, 0};  // Used in updateMagnetDirectionForRender()
  double mass = 0.0;
  double charge = 0.0;
  double base_charge = 0.0;  // p.base_charge = (type == ELECTRON) ? -E_CHARGE : E_CHARGE;
  double frequency = 0.0;
  double phase_offset = 0.0;
  Vec3 color{0, 0, 0};

  // Magnetic
  Vec3 magnet_dir{0, 1, 0};      // A constant
  double base_magnet = 0.0;      // Likely wrong.  Different value for Electron and Proton.
  double magnet_strength = 0.0;  // Magnetic momement strength.  Sinusoidal between 0 and 2 bohr magneton.

  // Below used for logging.
  bool clamped = false;                       // Did we lower the total energy?
  double dist_traveled_prev_step = 0.0;       // Distance traveled in previous timestep
  double dist_traveled_since_last_log = 0.0;  // Accumulated distance since last interval log

  // Precision loss tracking (two separate flags with different lifecycles):
  bool precision_loss_since_last_log =
      false;  // Sticky flag: Set when precision_loss_this_step occurs, only cleared by interval logger
  bool precision_loss_prev_step =
      false;  // Per-step flag: Recalculated fresh each physics step, used by maybeLogPairDetails()

  // Speed threshold tracking
  bool has_logged_v_threshold = false;       // Track if we've logged reaching 90% speed of light
  bool has_logged_planck_threshold = false;  // Track if we've logged exceeding Planck energy threshold (mvr/ℏ > 100)

  // Nearest neighbor tracking (for escape velocity logging)
  size_t nearest_neighbor_idx = 0;        // Index of nearest particle
  double nearest_neighbor_dist_sq = 0.0;  // Distance squared to nearest particle (working variable, not thread-safe)
  double nearest_neighbor_dist_sq_log =
      0.0;  // Distance squared to nearest particle (for logging, set after physics complete)

  vtkSmartPointer<vtkLODActor> actor;
  vtkSmartPointer<vtkTransform> actor_transform;
  // Non-uniform scale applied after orienting the actor; electrons widen in the dipole plane,
  // protons stretch along it.
  Vec3 actor_local_scale{1.0, 1.0, 1.0};
  bool align_actor_with_magnet = false;
  vtkSmartPointer<vtkActor> electron_force_actor;
  vtkSmartPointer<vtkActor> proton_force_actor;
  vtkSmartPointer<vtkTransform> electron_force_transform;
  vtkSmartPointer<vtkTransform> proton_force_transform;
  std::deque<vtkSmartPointer<vtkActor>> tail_actors;
  vtkSmartPointer<vtkActor> total_force_actor;
  vtkSmartPointer<vtkTransform> total_force_transform;
  vtkSmartPointer<vtkActor> total_electric_force_actor;
  vtkSmartPointer<vtkTransform> total_electric_force_transform;
  vtkSmartPointer<vtkActor> dipole_with_moving_charge_forces_actor;
  vtkSmartPointer<vtkTransform> dipole_with_moving_charge_forces_transform;
  vtkSmartPointer<vtkActor> dipole_dipole_force_actor;
  vtkSmartPointer<vtkTransform> dipole_dipole_force_transform;
  vtkSmartPointer<vtkActor> magnetic_field_actor;
  vtkSmartPointer<vtkTransform> magnetic_field_transform;
  vtkSmartPointer<vtkActor> moving_charge_force_actor;
  vtkSmartPointer<vtkTransform> moving_charge_force_transform;
  vtkSmartPointer<vtkBillboardTextActor3D> label_actor;
  Vec3 prev_total_force{0, 0, 0};
};

struct SimContext {
  std::vector<Particle> particles;
  std::atomic<bool> run_physics_calc_thread{true};
  std::atomic<double> time_step_duration{DEFAULT_TIME_STEP};
  std::atomic<double> baseline_time_step{DEFAULT_TIME_STEP};  // User's preferred timestep (before proximity adjustment)
  double simulation_time = 0.0;
  std::atomic<long> n_time_steps{0};            // Total number of time steps.  For logging and or debug.
  std::atomic<long> time_steps_this_frame{0};   // For logging and or debug.
  std::atomic<long> num_detailed_file_logs{0};  // Number of times we emitted detailed magnetic logging.
  long num_intermittent_logs{0};                // Number of times intermittent (periodic) logging occurred.
  std::atomic<bool> dynamic_logging_enabled{true};
  // Used when we want extra logging if particles are close
  std::atomic<double> min_particle_dist_sq{0.0};
  std::atomic<size_t> closest_particle_idx1{
      0};  // When particles are close we lower delta time to lower simulation error
  std::atomic<size_t> closest_particle_idx2{
      0};  // Simulation error occurs because of huge forces and particles moving fast.
  std::atomic<bool> is_proximity_slowed{false};         // True when timestep is reduced due to particle proximity
  std::atomic<bool> proximity_slowdown_enabled{false};  // Enable/disable proximity-based timestep adjustment
  std::atomic<double> base_log_interval_ms{DEFAULT_LOG_INTERVAL_MS};
  std::atomic<bool> log_vector_details_to_console{false};
  std::atomic<int> current_log_interval_ms{DEFAULT_LOG_INTERVAL_MS};
  std::atomic<bool> show_source_force_arrows{false};
  std::atomic<bool> should_save_error_screenshot{false};  // Set by physics thread when hitting error condition
  std::atomic<bool> request_interval_log{false};  // Set by physics thread to trigger immediate interval log
  double sum_of_proton_charges;                           // Equals: num_electrons * E_CHARGE;

  // VTK UI state
  vtkRenderer *renderer = nullptr;
  vtkRenderWindow *render_window = nullptr;
  vtkTextActor *fps_actor = nullptr;
  vtkTextActor *dt_actor = nullptr;
  vtkTextActor *steps_actor = nullptr;
  vtkTextActor *controls_actor = nullptr;
  vtkTextActor *perf_actor = nullptr;
  vtkTextActor *intermittent_log_actor = nullptr;
  vtkTimerLog *timer_log = nullptr;
  IOManager *io_manager = nullptr;

  // Screenshot session
  std::string screenshot_session_dir;
  std::atomic<int> screenshot_counter{0};
  std::atomic<int> screenshot_interval_ms{
      1000};                                // Default 1000ms (1 second), switches to faster when anomalies detected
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
