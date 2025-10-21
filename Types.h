// Central types for the simulation
#pragma once

#include <atomic>
#include <chrono>
#include <deque>
#include <vector>

#include <vtkSmartPointer.h>
#include <vtkActor.h>
#include <vtkLODActor.h>
#include <vtkTransform.h>

class vtkActor;
class vtkLODActor;
class vtkRenderer;
class vtkTextActor;
class vtkTimerLog;
class vtkTransform;

#include "Constants.h"
#include "Vector.h"

enum ParticleType
{
    ELECTRON,
    PROTON
};

struct Particle
{
    int index;
    ParticleType type;
    std::string type_str;
    volatile double pos[3];
    volatile double vel[3];
    volatile double total_force[3];
    volatile double e_force[3];              // Electric force.
    volatile double e_force_from_elctrns[3]; // Only used for visualization / debug.  Doesn't affect the physics of the simulation.
    volatile double e_force_from_protons[3]; // Only used for visualization / debug.
    volatile double electric_force_log[3];
    volatile double dipole_with_moving_charge_forces[3];     // Forces involving magnetic dipole moment (dipole-dipole + dipole-moving_charge).
    volatile double dipole_with_moving_charge_forces_log[3]; // Can't use the regular dipole_with_moving_charge_forces because that one gets zero'd out during calcs.
    volatile double dipole_dipole_force[3];
    // This one only gets set with correct values, not zero'd.
    // If use direct one, then will often visualize zero vector or partial zero vector.
    volatile double dipole_dipole_force_log[3];
    volatile double lorentz_force[3]; // Magnetic force caused by moving charges.
    volatile double lorentz_force_log[3];

    volatile double e_f_from_elctrns_for_vis[3];
    volatile double e_f_from_protons_for_vis[3];
    volatile double B_field[3];
    volatile double B_field_log[3]; // Used in updateMagnetDirectionForRender()
    double mass = 0.0;
    double charge = 0.0;
    double base_charge = 0.0; // p.base_charge = (type == ELECTRON) ? -E_CHARGE : E_CHARGE;
    double frequency = 0.0;
    double phase_offset = 0.0;
    Vec3 color{0, 0, 0};

    // Magnetic
    volatile double magnet_dir[3]; // A constant
    double base_magnet = 0.0;          // Likely wrong.  Different value for Electron and Proton.
    double magnet_strength = 0.0;      // Magnetic momement strength.  Sinusoidal between 0 and 2 bohr magneton.

    // Below used for logging.
    volatile bool clamped = false; // Did we lower the total energy?
    volatile int n_clamped = 0;    // Number of times we clamped between periodic logging.
    double max_energy = 0.0;       // Max energy calculated between a logging interval.
    double min_energy = 100;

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
};

struct SimulationContext
{
    std::vector<Particle> particles;
    std::atomic<bool> run_physics_calc_thread{true};
    std::atomic<double> time_step_duration{DEFAULT_TIME_STEP};
    double simulation_time = 0.0;
    std::atomic<long> n_time_steps{0};           // Total number of time steps.  For logging and or debug.
    std::atomic<long> time_steps_this_frame{0};  // For logging and or debug.
    std::atomic<long> num_detailed_file_logs{0}; // Number of times we emitted detailed magnetic logging.
    std::atomic<bool> dynamic_logging_enabled{false};
    // Used when we want extra logging if particles are close
    std::atomic<double> min_particle_dist_sq{0.0};
    std::atomic<double> base_log_interval_ms{DEFAULT_LOG_INTERVAL_MS};
    std::atomic<bool> log_coulomb_details{true};
    std::atomic<bool> log_energy_details{true};
    std::atomic<bool> log_force_details{true};
    std::atomic<bool> log_magnet_details{true};
    std::atomic<bool> log_vector_details_to_console{false};
    std::atomic<bool> show_source_force_arrows{false};
    std::atomic<bool> use_parallel_force_calc;  // Initialized from command line args in main.cpp
    double sum_of_proton_charges; // Equals: num_electrons * E_CHARGE;

    // VTK UI state
    vtkRenderer *renderer = nullptr;
    vtkTextActor *fps_actor = nullptr;
    vtkTextActor *dt_actor = nullptr;
    vtkTextActor *steps_actor = nullptr;
    vtkTextActor *controls_actor = nullptr;
    vtkTextActor *perf_actor = nullptr;
    vtkTimerLog *timer_log = nullptr;
    bool has_initial_camera_pose = false;
    Vec3 initial_camera_position{0.0, 0.0, 0.0};
    Vec3 initial_camera_focal_point{0.0, 0.0, 0.0};
    Vec3 initial_camera_view_up{0.0, 1.0, 0.0};
    std::chrono::steady_clock::time_point start_time = std::chrono::steady_clock::time_point{};
    std::chrono::steady_clock::time_point last_fps_update_time;
    int frame_count = 0;

    // Camera orbit animation state
    bool camera_orbit_active = false;
    std::chrono::steady_clock::time_point orbit_start_time;
    double orbit_duration_seconds = 10.0;
    Vec3 orbit_start_position{0.0, 0.0, 0.0};
    Vec3 orbit_focal_point{0.0, 0.0, 0.0};
    Vec3 orbit_view_up{0.0, 1.0, 0.0};
};

// Global context (defined in main.cpp)
extern SimulationContext g_ctx;
