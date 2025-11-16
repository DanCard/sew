// Particle types and data structures
#pragma once

#include <vtkActor.h>
#include <vtkLODActor.h>
#include <vtkSmartPointer.h>
#include <vtkTransform.h>

#include <deque>
#include <string>

class vtkBillboardTextActor3D;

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
  // Forces involving magnetic dipole moment (dipole-dipole + dipole-moving_charge).
  Vec3 dipole_with_moving_charge_forces{0, 0, 0};
  Vec3 dipole_dipole_force{0, 0, 0};
  Vec3 lorentz_force{0, 0, 0};  // Magnetic force caused by moving charges.

  Vec3 B_field{0, 0, 0};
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

  // Below only used for visualization / debug.  Doesn't affect the physics of the simulation.

  // Need two sets of variables because first set gets cleared and separate threads reading.
  Vec3 e_force_from_elctrns{0, 0, 0};      // Only used for visualization / debug.
  Vec3 e_force_from_protons{0, 0, 0};      // Only used for visualization / debug.
  Vec3 e_f_from_elctrns_for_vis{0, 0, 0};  // Set from above variable.  Doesn't get cleared.  Thread safe.
  Vec3 e_f_from_protons_for_vis{0, 0, 0};

  // -----------------------------------------------------------------------
  // Below only used for logging.  Doesn't affect physics of the simulation.
  // -----------------------------------------------------------------------

  Vec3 electric_force_log{0, 0, 0};  // Thread safe version that doesn't get cleared.
  Vec3 B_field_log{0, 0, 0};         // Used in updateMagnetDirectionForRender()

  // This one only gets set with correct values, not zero'd.
  // If use direct one, then will often visualize zero vector or partial zero vector.
  Vec3 dipole_dipole_force_log{0, 0, 0};
  Vec3 lorentz_force_log{0, 0, 0};

  // Can't use the regular dipole_with_moving_charge_forces because that one gets zero'd out during calcs.
  Vec3 dipole_with_moving_charge_forces_log{0, 0, 0};  // Thread safe

  size_t nearest_neighbor_idx;
  double nearest_neighbor_dist_sq;
  double nearest_neighbor_dist_sq_log;
  // We compare velocity when particles get close, and clamp the exit velocity to entry velocity.
  bool proximity_ring_clamped = false;
  bool trigger_detail_log = false;  // Trigger detailed logging after outer ring crossing

  // Precision loss tracking (two separate flags with different lifecycles):
  // Sticky flag: Set when precision_loss_this_step occurs, only cleared by interval logger
  bool precision_loss_since_last_log = false;
  // Per-step flag: Recalculated fresh each physics step, used by maybeLogPairDetails()
  bool precision_loss_prev_step = false;

  // Below used for visualization

  vtkSmartPointer<vtkLODActor> actor;
  vtkSmartPointer<vtkTransform> actor_transform;
  // Non-uniform scale applied after orienting the actor; electrons widen in the dipole plane,
  // protons stretch along it.
  Vec3 actor_local_scale{1.0, 1.0, 1.0};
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
};
