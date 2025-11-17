#include "Physics.h"

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <csignal>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <sstream>
#include <string>
#include <system_error>
#include <vector>

#include "Constants.h"
#include "IOManager.h"
#include "LogPhysics.h"
#include "Vector.h"

#if defined(_MSC_VER)
#include <intrin.h>
#endif

namespace {
constexpr double CLAMP_TOTAL_ENERGY = 1e-9;              // Trial and error
constexpr double R0_POTENTIAL_WELL = 9e-14;              // Inside this radius, potential energy is zero
constexpr double BOHR_RADIUS = 5.29177210903e-11;        // meters
constexpr double DONT_ESCAPE_RADIUS = BOHR_RADIUS / 32;  // A cheat for digital errors of gaining energy.
constexpr double DONT_ESCAPE_RADIUS_SQ = DONT_ESCAPE_RADIUS * DONT_ESCAPE_RADIUS;

struct RingConfig {
  double distance;
  double clamp_ratio;
  const char* name;
};

constexpr RingConfig RINGS[] = {
    {2.0e-15, 1.01, "· INNER "},  // Ring 0: inner
    {1.0e-14, 1.01, "⊙ middle"},  // Ring 1: middle
    {2.0e-14, 1.01, "◯ OUTER "}   // Ring 2: outer
};
constexpr size_t NUM_RINGS = sizeof(RINGS) / sizeof(RINGS[0]);

struct PairClampState {
  bool ring_active[NUM_RINGS] = {};
  double ring_entry_speed[NUM_RINGS][2] = {};
  double ring_entry_dist[NUM_RINGS] = {};
};

static PairClampState pair_state[MAX_CACHED_PARTICLES][MAX_CACHED_PARTICLES];

void triggerDebuggerBreak() {
#if defined(_MSC_VER)
  __debugbreak();
#elif defined(SIGTRAP)
  std::raise(SIGTRAP);
#else
  std::raise(SIGABRT);
#endif
}

void enforceEscapeRadius(SimContext& ctx) {
  for (size_t i = 0; i < ctx.particles.size(); ++i) {
    auto& pa = ctx.particles[i];
    if (magnitude_sq(pa.pos) > DONT_ESCAPE_RADIUS_SQ) {
      Vec3 dir_to_origin = normalize(pa.pos) * -1.0;
      constexpr double RETURN_VELOCITY = 1e7;  // Gently steer the particle back toward the nucleus.
      Vec3 new_velocity = dir_to_origin * RETURN_VELOCITY;
      std::cout << "\tPARTICLE " << i << " EXCEEDED DON'T ESCAPE RADIUS. Nudging inward.  Old vel: " << pa.vel
                << " new vel: " << new_velocity << "\n";
      pa.vel = new_velocity;
      pa.pos = normalize(pa.pos) * DONT_ESCAPE_RADIUS * 0.90;
    }
  }
}

void checkPairImpulseClamp(Particle& p1, Particle& p2, size_t i, size_t j, double dist) {
  auto& state = pair_state[i][j];

  // Process all rings from innermost to outermost
  for (size_t ring_idx = 0; ring_idx < NUM_RINGS; ++ring_idx) {
    const auto& ring = RINGS[ring_idx];
    bool inside_ring = dist < ring.distance;

    // Track entry to ring
    if (inside_ring && !state.ring_active[ring_idx]) {
      state.ring_active[ring_idx] = true;
      state.ring_entry_speed[ring_idx][0] = magnitude(p1.vel);
      state.ring_entry_speed[ring_idx][1] = magnitude(p2.vel);
      state.ring_entry_dist[ring_idx] = dist;

      // Log entry for outer rings only (ring_idx >= 1)
      if (ring_idx > 0) {
        std::ostringstream msg;
        msg << "◎ " << ring.name << " entry " << std::scientific << std::setprecision(2) << dist << " " << p1.short_name
            << " v:" << state.ring_entry_speed[ring_idx][0] << " " << p2.short_name
            << " v:" << state.ring_entry_speed[ring_idx][1] << "\n";
        logRingEvent(ring_idx, msg.str());

        // Trigger detailed logging after outer ring crossing
        p1.ring_log_event = true;
        p2.ring_log_event = true;
      }
    }

    // Check exit from ring
    if (!inside_ring && state.ring_active[ring_idx]) {
      state.ring_active[ring_idx] = false;

      Particle* particles[] = {&p1, &p2};
      double v_exit[2];
      double v_final[2];

      // Clamp both particles
      for (size_t p_idx = 0; p_idx < 2; ++p_idx) {
        Particle& p = *particles[p_idx];
        v_exit[p_idx] = magnitude(p.vel);
        double allowed = state.ring_entry_speed[ring_idx][p_idx] * ring.clamp_ratio;

        v_final[p_idx] = v_exit[p_idx];
        /*
        The allowed > 1e-6 check prevents clamping when the entry speed is too low. Here's why:
        The Issue:
          If a particle enters the ring with very low velocity (near zero), then allowed is also near zero. Without the
          safety check:

        Problem scenario:
          1. Particle enters ring at v = 1e-10 m/s (essentially stationary)
          2. allowed = 1e-10 × 1.001 = 1.001e-10 m/s
          3. Particle gains energy from interaction, exits at v = 1e6 m/s
          4. We'd clamp it back to 1.001e-10 m/s ❌

          This would incorrectly freeze a particle that was legitimately? accelerated

          The Fix:

          if (v_exit > allowed && allowed > 1e-6) {

          Only clamp if the entry speed was significant (> 1 μm/s). This ensures:
          - ✅ We clamp particles that entered fast and gained energy
          - ✅ We DON'T clamp particles that entered slowly/stationary
          - ✅ Avoids numerical issues with near-zero velocities
        */
        if (v_exit[p_idx] > allowed && allowed > 1e-6) {
          double gamma = 1.0 / std::sqrt(1.0 - (allowed * allowed) / (C * C));
          double p_new_mag = p.mass * allowed * gamma;
          double scale = p_new_mag / magnitude(p.momentum);
          p.momentum = p.momentum * scale;
          p.vel = p.momentum * (C / std::sqrt(p.mass * p.mass * C * C + magnitude_sq(p.momentum)));
          v_final[p_idx] = magnitude(p.vel);
        }
      }

      // Log the exit event (logging separated from physics)
      std::ostringstream msg;
      msg << ring.name << " ring @ " << std::scientific << std::setprecision(2) << state.ring_entry_dist[ring_idx]
          << "m: " << p1.short_name << " (enter:" << state.ring_entry_speed[ring_idx][0] << " exit:" << v_exit[0]
          << " clamped:" << v_final[0] << ") " << p2.short_name << " (enter:" << state.ring_entry_speed[ring_idx][1]
          << " exit:" << v_exit[1] << " clamped:" << v_final[1] << ") " << "\n";
      logRingEvent(ring_idx, msg.str());

      // Trigger detailed logging after outer ring exit
      if (ring_idx == 1) {
        p1.ring_log_event = true;
        p2.ring_log_event = true;
      }
    }
  }
}

/*
    MAGNETIC FORCE CALCULATIONS
    ===========================

    This implementation explicitly separates all FOUR magnetic interactions between two particles:

    Each particle has TWO sources of magnetic fields:
        A) Intrinsic magnetic dipole moment (μ = magnet_dir × magnet_strength)
        B) Magnetic field from moving charge (Biot-Savart law: B = (μ₀/4π) × (q v × r̂) / r²)

    Therefore, for each particle pair, we need FOUR force calculations:

    1) DIPOLE → DIPOLE interaction
       Force between the two intrinsic magnetic moments
       F ∝ (μ₁·μ₂)/r⁴ with angular dependencies

    2) DIPOLE → MOVING CHARGE interaction
       Force on particle 1's dipole from the B-field created by particle 2's moving charge
       F = ∇(μ₁ · B₂_moving_charge)

    3) MOVING CHARGE → DIPOLE interaction
       Force on particle 2's moving charge from the B-field created by particle 1's dipole
       This is the Lorentz force: F = q₂(v₂ × B₁_dipole)

    4) MOVING CHARGE → MOVING CHARGE interaction
       Lorentz force on particle 2's moving charge from particle 1's moving charge B-field
       F = q₂(v₂ × B₁_moving_charge)

    Note: Interactions 3 and 4 are computed in two steps:
          - In calcPairForces: accumulate B-field contributions into pa.B_field
          - In calcEnergyForParticle: apply Lorentz force F = q(v × B_total)
*/
double calcPairForces(Particle& p1, Particle& p2, SimContext* ctx, size_t i, size_t j) {
  Vec3 dist_vec = p2.pos - p1.pos;
  double distance_len_sq = magnitude_sq(dist_vec);

  /*
      ELECTRIC FORCE (Coulomb force between instantaneous particle charges)
  */
  // Hack.  Would be nice if simulation could handle it with smaller values, or without.
  constexpr double FORCE_SOFTENING_FACTOR_SQ = 1e-16 * 1e-16;
  double dist_len_sq_safe = distance_len_sq + FORCE_SOFTENING_FACTOR_SQ;
  double dist_len_safe = std::sqrt(dist_len_sq_safe);
  Vec3 unit_dist_vec_from_p1_to_p2 = dist_vec / dist_len_safe;

  // - = attractive force
  double e_force_scalar = (K_COULOMB * p1.charge * p2.charge) / dist_len_sq_safe;
  Vec3 e_force_vec = unit_dist_vec_from_p1_to_p2 * e_force_scalar;

  p1.e_force -= e_force_vec;
  p2.e_force += e_force_vec;

  ParticleInteraction* interaction;
  if (ctx->particles.size() <= MAX_CACHED_PARTICLES) {
    // Get static interaction cache (initialized on first call, updated each timestep)
    interaction = updateInteraction(i, j, dist_len_safe, e_force_vec);
  } else {
    cout << "interaction cache handles up to max " << MAX_CACHED_PARTICLES << " particles.";
    triggerDebuggerBreak();
  }

  // Track force sources for visualization
  Vec3 force_on_p1 = e_force_vec * -1.0;
  Vec3 force_on_p2 = e_force_vec;
  // Force on p1 comes FROM p2
  if (p2.type == PROTON) {
    p1.e_force_from_protons += force_on_p1;
    p2.e_force_from_protons += force_on_p2;
  } else {
    p1.e_force_from_elctrns += force_on_p1;
    p2.e_force_from_elctrns += force_on_p2;
  }

  /*
      MAGNETIC INTERACTION 1 of 4: DIPOLE ↔ DIPOLE
      =============================================
      Force between the intrinsic magnetic dipole moments of both particles.

      Symbol definitions:
      - μ (mu) = magnetic dipole moment vector of a particle (units: A·m² or J/T)
                 In code: μ = direction × strength
                 Example: p1_dipole_moment = p1.magnet_dir × p1.magnet_strength
                 https://en.wikipedia.org/wiki/Magnetic_dipole#Magnetic_moment
      - μ₀ (mu-naught) = magnetic constant (permeability of free space)
                         In code: K_MAGNETIC = μ₀/(4π) = 10⁻⁷ H/m

      Force formula: F = (3μ₀/4πr⁴) × [terms involving μ₁, μ₂, and r̂]

      This is the classic magnetic dipole-dipole interaction.
      Reference: Jackson, "Classical Electrodynamics" 3rd ed., eq. 5.58
      https://en.wikipedia.org/wiki/Magnetic_dipole#Forces_between_two_magnetic_dipoles
  */
  Vec3 p1_dipole_moment = p1.magnet_dir * p1.magnet_strength;
  Vec3 p2_dipole_moment = p2.magnet_dir * p2.magnet_strength;

  double p1_moment_dot_rhat = dot(p1_dipole_moment, unit_dist_vec_from_p1_to_p2);
  double p2_moment_dot_rhat = dot(p2_dipole_moment, unit_dist_vec_from_p1_to_p2);
  double mu1_dot_mu2 = dot(p1_dipole_moment, p2_dipole_moment);

  double softened_distance_to_the_fourth = dist_len_sq_safe * dist_len_sq_safe;
  double dipole_force_prefactor = (3.0 * K_MAGNETIC) / softened_distance_to_the_fourth;

  // Force components from dipole-dipole interaction (see Jackson EM, eq. 5.58)
  Vec3 dipole_component_1 = p2_dipole_moment * p1_moment_dot_rhat;
  Vec3 dipole_component_2 = p1_dipole_moment * p2_moment_dot_rhat;
  Vec3 dipole_component_3 = unit_dist_vec_from_p1_to_p2 * mu1_dot_mu2;
  Vec3 dipole_component_4 = unit_dist_vec_from_p1_to_p2 * (-5.0 * p1_moment_dot_rhat * p2_moment_dot_rhat);

  Vec3 net_dipole_components = dipole_component_1 + dipole_component_2 + dipole_component_3 + dipole_component_4;

  interaction[1].dip_dip_f_vec = net_dipole_components * dipole_force_prefactor;
  interaction[0].dip_dip_f_vec = -1 * interaction[1].dip_dip_f_vec;

  p1.dipole_dipole_force += interaction[0].dip_dip_f_vec;
  p2.dipole_dipole_force += interaction[1].dip_dip_f_vec;

  /*
      MAGNETIC INTERACTION 2 and 3 of 4: DIPOLE ↔ MOVING CHARGE B-FIELD
      ============================================================
      Force on each particle's DIPOLE due to the B-field from the other particle's MOVING CHARGE.

      Symbol definitions:
      - μ (mu) = magnetic dipole moment vector of a particle (units: A·m² or J/T)
                 In code: p1_dipole_moment = p1.magnet_dir × p1.magnet_strength
                 https://en.wikipedia.org/wiki/Magnetic_dipole#Magnetic_moment

      - μ₀ (mu-naught) = magnetic constant (permeability of free space) ≈ 1.257×10⁻⁶ H/m
                         In code: K_MAGNETIC = μ₀/(4π) = 10⁻⁷ H/m
                         https://en.wikipedia.org/wiki/Vacuum_permeability

      The magnetic field from a moving point charge (Biot-Savart law):
          B = (μ₀/4π) × (q v × r̂) / r²

      Force on a magnetic dipole in a non-uniform field:
          F = ∇(μ · B)

      For a dipole μ₂ in the field B₁ from particle 1's moving charge:
          F₂ = (μ₀/4π) × (q₁/r³) × [(μ₂ × v₁) - 3(μ₂ × v₁)·r̂ r̂]

      References:
      https://en.wikipedia.org/wiki/Biot%E2%80%93Savart_law#Point_charge_at_constant_vel

      https://en.wikipedia.org/wiki/Magnetic_dipole#Forces_between_two_magnetic_dipoles
  */
  double softened_distance_cubed = dist_len_safe * dist_len_sq_safe;
  double inverse_softened_distance_cubed = 1.0 / softened_distance_cubed;

  // Force on p2's dipole from p1's moving charge B-field
  Vec3 mu2_cross_v1 = cross(p2_dipole_moment, p1.vel);
  double mu2_cross_v1_dot_rhat = dot(mu2_cross_v1, unit_dist_vec_from_p1_to_p2);
  double charge_field_coeff_p1 = K_MAGNETIC * p1.charge * inverse_softened_distance_cubed;
  interaction[1].dipole_moving_charge_force =
      (mu2_cross_v1 - 3.0 * mu2_cross_v1_dot_rhat * unit_dist_vec_from_p1_to_p2) * charge_field_coeff_p1;

  // Force on p1's dipole from p2's moving charge B-field
  Vec3 unit_vec_from_p2_to_p1 = -1.0 * unit_dist_vec_from_p1_to_p2;
  Vec3 mu1_cross_v2 = cross(p1_dipole_moment, p2.vel);
  double mu1_cross_v2_dot_rhat = dot(mu1_cross_v2, unit_vec_from_p2_to_p1);
  double charge_field_coeff_p2 = K_MAGNETIC * p2.charge * inverse_softened_distance_cubed;
  interaction[0].dipole_moving_charge_force =
      (mu1_cross_v2 - 3.0 * mu1_cross_v2_dot_rhat * unit_vec_from_p2_to_p1) * charge_field_coeff_p2;

  p2.dipole_with_moving_charge_forces += interaction[1].dipole_moving_charge_force;
  p1.dipole_with_moving_charge_forces += interaction[0].dipole_moving_charge_force;

  /*
      MAGNETIC INTERACTIONS 4 of 4: MOVING CHARGES ↔ MAGNETIC FIELDS
      =============================================================
      These are Lorentz forces: F = q(v × B)

      Interaction 4: Force on moving charge from MOVING CHARGE B-field

      Symbol definitions:
      - μ (mu) = magnetic dipole moment vector (units: A·m² or J/T)
      - μ₀ (mu-naught) = magnetic constant, K_MAGNETIC = μ₀/(4π) = 10⁻⁷ H/m
      - q = electric charge (Coulombs)
      - v = velocity (m/s)
      - B = magnetic field (Tesla)

      We accumulate the total B-field at each particle location here,
      then apply the Lorentz force in calcEnergyForParticle.

      B-field from a magnetic dipole at distance r:
          B_dipole = (μ₀/4πr³) × [3(μ·r̂)r̂ - μ]

      B-field from a moving charge (Biot-Savart):
          B_charge = (μ₀/4π) × (q/r²) × (v × r̂)

      Reference: https://en.wikipedia.org/wiki/Lorentz_force
  */

  // B-field at p2's location from p1's dipole
  Vec3 dipole_field_projection_from_p1 = 3.0 * p1_moment_dot_rhat * unit_dist_vec_from_p1_to_p2;
  Vec3 B_dipole_from_p1_at_p2 =
      (K_MAGNETIC / softened_distance_cubed) * (dipole_field_projection_from_p1 - p1_dipole_moment);

  // B-field at p2's location from p1's moving charge (Biot-Savart)
  Vec3 B_biot_savart_from_p1_at_p2 =
      (K_MAGNETIC * p1.charge / dist_len_sq_safe) * cross(p1.vel, unit_dist_vec_from_p1_to_p2);

  // Total B-field at p2 from p1 (both dipole and moving charge contributions)
  interaction[1].B_total_from_ot_at_me = B_dipole_from_p1_at_p2 + B_biot_savart_from_p1_at_p2;
  p2.B_field += interaction[1].B_total_from_ot_at_me;

  // B-field at p1's location from p2's dipole
  double p2_moment_dot_rhat_at_p1 = dot(p2_dipole_moment, unit_vec_from_p2_to_p1);
  Vec3 dipole_field_projection_from_p2 = 3.0 * p2_moment_dot_rhat_at_p1 * unit_vec_from_p2_to_p1;
  Vec3 B_dipole_from_p2_at_p1 =
      (K_MAGNETIC / softened_distance_cubed) * (dipole_field_projection_from_p2 - p2_dipole_moment);

  // B-field at p1's location from p2's moving charge (Biot-Savart)
  Vec3 B_biot_savart_from_p2_at_p1 =
      (K_MAGNETIC * p2.charge / dist_len_sq_safe) * cross(p2.vel, unit_vec_from_p2_to_p1);

  // Total B-field at p1 from p2 (both dipole and moving charge contributions)
  interaction[0].B_total_from_ot_at_me = B_dipole_from_p2_at_p1 + B_biot_savart_from_p2_at_p1;
  p1.B_field += interaction[0].B_total_from_ot_at_me;

  // Track nearest neighbor to each particle
  if (distance_len_sq < p1.nearest_neighbor_dist_sq) {
    p1.nearest_neighbor_dist_sq = distance_len_sq;
    p1.nearest_neighbor_idx = j;
  }
  if (distance_len_sq < p2.nearest_neighbor_dist_sq) {
    p2.nearest_neighbor_dist_sq = distance_len_sq;
    p2.nearest_neighbor_idx = i;
  }

  // Log details near singularities
  maybeLogPairDetails(ctx, interaction);
  checkPairImpulseClamp(p1, p2, i, j, dist_len_safe);
  return distance_len_sq;
}

void applyEnergyClamping(Particle& pa, SimContext& ctx) {
  return;
  if (pa.type == ELECTRON) {
    double r = magnitude(pa.pos);
    if (r > R0_POTENTIAL_WELL) {
      // Relativistic energy calculations and clamping
      double ke = calcRelativisticKineticEnergy(pa.momentum, pa.mass);
      double total_energy = ke;
      double pe = 0;
      pe = (K_COULOMB * E_CHARGE * ctx.sum_of_proton_charges) * (1.0 / R0_POTENTIAL_WELL - 1.0 / r);
      total_energy += pe;

      // Energy clamping to prevent escape
      if (dot(pa.pos, pa.vel) > 0.0) {
        if (total_energy > CLAMP_TOTAL_ENERGY) {
          Vec3 old_vel = pa.vel;
          // Clamp momentum instead of velocity for relativistic case
          // Scale momentum to reduce total energy
          pa.momentum = pa.momentum * 0.8;
          // Recalculate velocity from reduced momentum
          double p_mag_new = magnitude(pa.momentum);
          double denom = std::sqrt(pa.mass * pa.mass * C * C + p_mag_new * p_mag_new);
          pa.vel = pa.momentum * (C / denom);
          pa.proximity_ring_clamped = true;
          logEnergyClamp(ctx, pa, total_energy, ke, pe, old_vel);
        }
      }
    }
  }
}

void calcEnergyForParticle(Particle& pa, SimContext& ctx, double dt) {
  /*
      MAGNETIC INTERACTIONS part 4 (continued): Apply Lorentz Force
      =============================================================

      Now that pa.B_field contains the superposition of all B-field contributions
      from all other particles (both their dipoles and moving charges), we apply
      the Lorentz force:

      F_Lorentz = q(v × B_total)

      This accounts for:
          - Interaction 3: Force on this moving charge from other particles' DIPOLE fields
          - Interaction 4: Force on this moving charge from other particles' MOVING CHARGE fields
  */

  pa.lorentz_force = pa.charge * cross(pa.vel, pa.B_field);
  // Total force from electric and magnetic sources
  pa.total_force = pa.e_force + pa.dipole_dipole_force + pa.dipole_with_moving_charge_forces + pa.lorentz_force;

  // Save for logging
  pa.electric_force_log = pa.e_force;
  pa.dipole_with_moving_charge_forces_log = pa.dipole_with_moving_charge_forces;
  pa.dipole_dipole_force_log = pa.dipole_dipole_force;
  pa.lorentz_force_log = pa.lorentz_force;
  pa.B_field_log = pa.B_field;
  pa.nearest_neighbor_dist_sq_log = pa.nearest_neighbor_dist_sq;

#if !CALCULATE_MAGNET_DIR_IN_RENDER_THREAD
  // Update magnetic dipole direction to align with local B-field
  constexpr double MAGNET_DIR_MIN_FIELD_SQ = 1e-28;
  constexpr double MAGNET_DIR_SMOOTH_ALPHA = 0.15;
  constexpr double MAGNET_DIR_MIN_BLEND_NORM_SQ = 1e-30;

  double B_field_mag_sq = magnitude_sq(pa.B_field);
  if (B_field_mag_sq > MAGNET_DIR_MIN_FIELD_SQ) {
    Vec3 desired_dir = normalize(pa.B_field);
    Vec3 blended_dir = pa.magnet_dir * (1.0 - MAGNET_DIR_SMOOTH_ALPHA) + desired_dir * MAGNET_DIR_SMOOTH_ALPHA;
    double blended_mag_sq = magnitude_sq(blended_dir);
    if (blended_mag_sq > MAGNET_DIR_MIN_BLEND_NORM_SQ) {
      pa.magnet_dir = normalize(blended_dir);
    } else {
      pa.magnet_dir = desired_dir;
    }
  }
#endif

  // Update visualization force components
  pa.e_f_from_elctrns_for_vis = pa.e_force_from_elctrns;
  pa.e_f_from_protons_for_vis = pa.e_force_from_protons;

  // Relativistic integration: F = dp/dt
  // Update momentum from force
  pa.momentum = pa.momentum + pa.total_force * dt;

  // Calculate velocity from relativistic momentum: v = pc/sqrt(m²c² + p²)
  // Background on this energy-momentum relation: https://en.wikipedia.org/wiki/Energy%E2%80%93momentum_relation
  double p_len_sq = magnitude_sq(pa.momentum);
  double mass_c = pa.mass * C;
  double mass_c_sq = mass_c * mass_c;
  double denom_sq = p_len_sq + mass_c_sq;
  // pa.vel = {0.0, 0.0, 0.0};
  if (denom_sq > 0.0 && p_len_sq > 0.0) {
    // Compute β² = (|pa|c / E)² = p² / (p² + m²c²) and clamp it to [0,1] to handle rounding.
    double beta_sq = p_len_sq / denom_sq;
    if (beta_sq > 1.0) {
      beta_sq = 1.0;
    } else if (beta_sq < 0.0) {
      beta_sq = 0.0;
    }
    // Recover speed = βc guarded against floating-point overshoot of c.
    double speed = std::sqrt(beta_sq) * C;
    if (speed >= C) {
      speed = std::nextafter(C, 0.0);  // Guard against floating-point overshoot.
    }
    // Momentum direction is safe because we already gate on |pa| > 0.
    double p_len = std::sqrt(p_len_sq);
    Vec3 direction = pa.momentum / p_len;
    pa.vel = direction * speed;
  } else {
    std::cerr << "\n⚠️ False: denom_sq > 0.0 && p_len_sq > 0.0\n"
              << "  Denom_sq " << denom_sq << "   p_len_sq " << p_len_sq << "\n"
              << "  Particle: " << pa.short_name << " (" << (pa.type == ELECTRON ? "electron" : "proton") << ")\n"
              << "  c   = " << C << " m/s\n"
              << "  |p| = " << std::sqrt(p_len_sq) << " kg·m/s\n"
              << "  p   = " << pa.momentum << "\n"
              << "  m   = " << pa.mass << " kg\n"
              << "  dt  = " << dt << " s\n"
              << "  sim_time = " << ctx.simulation_time << " s\n"
              << "  step = " << ctx.n_time_steps.load() << "\n"
              << "  Breaking into debugger...\n"
              << std::flush;
    std::abort();
  }

  // Sanity check: velocity should never exceed speed of light
  double v_mag = magnitude(pa.vel);
  if (v_mag > C) {
    std::cerr << "\n⚠️  RELATIVISTIC ERROR: Velocity exceeds speed of light!\n"
              << "  Particle: " << pa.short_name << " (" << (pa.type == ELECTRON ? "electron" : "proton")
              << ")\n"
              // << "  Dist = " <<
              << "  |v| = " << std::scientific << std::setprecision(6) << v_mag << " m/s\n"
              << "  c   = " << C << " m/s\n"
              << "  |v|/c = " << (v_mag / C) << "\n"
              << "  |p| = " << std::sqrt(p_len_sq) << " kg·m/s\n"
              << "  p   = " << pa.momentum << "\n"
              << "  m   = " << pa.mass << " kg\n"
              << "  dt  = " << dt << " s\n"
              << "  sim_time = " << ctx.simulation_time << " s\n"
              << "  step = " << ctx.n_time_steps.load() << "\n"
              << "  Breaking into debugger...\n"
              << std::flush;
    v_mag = C;
    std::abort();
  }

  // Update position
  pa.prev_pos = pa.pos;
  Vec3 dist = pa.vel * dt;
  pa.pos = pa.pos + dist;
  Vec3 actual_dist = pa.pos - pa.prev_pos;

  // Set a flag when position wasn't updated because lack of precision.  Causes: dt too small and or velocity too small.
  double expected_dist_len = magnitude(dist);
  double actual_dist_len = magnitude(actual_dist);

  pa.precision_loss_prev_step = expected_dist_len > 1e-30 && actual_dist_len == 0.0;
  if (pa.precision_loss_prev_step) {
    pa.precision_loss_since_last_log = true;  // Sticky flag - only cleared by interval logger
  }

  applyEnergyClamping(pa, ctx);
}

/**
 * Reset force accumulators and update particle properties for the next timestep
 */
void prepareParticlesForTimestep(SimContext* ctx, double sim_time) {
  double current_phase = 0.0;

  for (auto& pa : ctx->particles) {
    pa.e_force = {0, 0, 0};
    pa.dipole_with_moving_charge_forces = {0, 0, 0};
    pa.e_force_from_elctrns = {0, 0, 0};
    pa.e_force_from_protons = {0, 0, 0};
    pa.B_field = {0, 0, 0};
    pa.dipole_dipole_force = {0, 0, 0};
    current_phase = 2.0 * PI * pa.frequency * sim_time + pa.phase_offset;
    pa.charge = pa.base_charge * (1.0 + cos(current_phase));
    pa.magnet_strength = pa.base_magnet * (1.0 + cos(current_phase + PI));
    pa.nearest_neighbor_dist_sq = std::numeric_limits<double>::max();
  }
}

/**
 * Calculate all pairwise forces between particles
 * Returns the minimum distance squared and indices of closest pair
 */
double calcAllPairForces(SimContext* ctx, size_t& closest_idx1, size_t& closest_idx2) {
  double min_dist_sq = std::numeric_limits<double>::max();
  closest_idx1 = 0;
  closest_idx2 = 0;
  resetDetailedLogState();

  for (size_t i = 0; i < ctx->particles.size(); ++i) {
    for (size_t j = i + 1; j < ctx->particles.size(); ++j) {
      auto& p1 = ctx->particles[i];
      auto& p2 = ctx->particles[j];
      double distance_len_sq = calcPairForces(p1, p2, ctx, i, j);
      if (distance_len_sq < min_dist_sq) {
        min_dist_sq = distance_len_sq;
        closest_idx1 = i;
        closest_idx2 = j;
      }
    }
  }

  return min_dist_sq;
}

/**
 * Calculate adaptive timestep based on particle proximity and motion
 * Slows down simulation when particles are very close to improve accuracy
 */
double calculateAdaptiveTimestep(SimContext* ctx, double min_dist_sq, size_t closest_idx1, size_t closest_idx2) {
  double baseline_dt = ctx->baseline_time_step.load();
  double new_dt;
  bool is_proximity_slowed = false;

  if (ctx->proximity_slowdown_enabled.load()) {
    constexpr double PROXIMITY_SLOWDOWN_FACTOR = 0.001;  // Slow down of DEFAULT_TIME_STEP when very close
    constexpr double VERY_CLOSE_THRESHOLD = 5e-15;       // Always slow down
    constexpr double CLOSE_THRESHOLD = 2e-14;            // Slow down if moving apart
    constexpr double VERY_CLOSE_THRESHOLD_SQ = VERY_CLOSE_THRESHOLD * VERY_CLOSE_THRESHOLD;
    constexpr double CLOSE_THRESHOLD_SQ = CLOSE_THRESHOLD * CLOSE_THRESHOLD;
    double slow_dt = DEFAULT_TIME_STEP * PROXIMITY_SLOWDOWN_FACTOR;

    // Skip proximity slowdown if user's baseline is already slower than our target
    if (baseline_dt <= slow_dt) {
      // User has manually set a very slow timestep - respect it
      new_dt = baseline_dt;
      is_proximity_slowed = false;
    } else {
      // Check if closest particles are moving apart
      Vec3 rel_pos = ctx->particles[closest_idx2].pos - ctx->particles[closest_idx1].pos;
      Vec3 rel_vel = ctx->particles[closest_idx2].vel - ctx->particles[closest_idx1].vel;
      bool moving_apart = dot(rel_vel, rel_pos) > 0.0;

      // Determine if we should slow down based on distance and direction
      bool should_slow_down = false;
      if (min_dist_sq < VERY_CLOSE_THRESHOLD_SQ) {
        // Very close (< 5 fm) - always slow down regardless of direction
        should_slow_down = true;
      } else if (min_dist_sq < CLOSE_THRESHOLD_SQ && moving_apart) {
        // Close (< 20 fm) AND moving apart - slow down
        should_slow_down = true;
      }

      if (should_slow_down) {
        new_dt = slow_dt;
        is_proximity_slowed = true;
      } else {
        // Normal speed - either far apart, or close but approaching
        new_dt = baseline_dt;
        is_proximity_slowed = false;
      }
    }
  } else {
    // Proximity slowdown disabled - always use baseline timestep
    new_dt = baseline_dt;
    is_proximity_slowed = false;
  }

  ctx->is_proximity_slowed.store(is_proximity_slowed);

  // Log proximity slowdown/speedup transitions (throttled to max once per 5 seconds)
  static bool prev_proximity_slowed = false;
  static auto last_proximity_log_time = std::chrono::steady_clock::now() - std::chrono::seconds(10);
  auto now = std::chrono::steady_clock::now();

  if (is_proximity_slowed && !prev_proximity_slowed) {
    // Transition to slowed state
    if (std::chrono::duration_cast<std::chrono::seconds>(now - last_proximity_log_time).count() >= 5) {
      constexpr double VERY_CLOSE_THRESHOLD_SQ = 5e-16 * 5e-16;
      double min_dist = std::sqrt(min_dist_sq);
      Vec3 rel_pos = ctx->particles[closest_idx2].pos - ctx->particles[closest_idx1].pos;
      Vec3 rel_vel = ctx->particles[closest_idx2].vel - ctx->particles[closest_idx1].vel;
      bool moving_apart = dot(rel_vel, rel_pos) > 0.0;
      bool very_close = min_dist_sq < VERY_CLOSE_THRESHOLD_SQ;

      std::cout << "⚠ PROXIMITY SLOWDOWN: " << ctx->particles[closest_idx1].short_name << "↔"
                << ctx->particles[closest_idx2].short_name << " particles "
                << (very_close ? "< 0.5 fm" : "< 5 fm and moving apart") << " at " << std::scientific
                << std::setprecision(2) << min_dist << " m (" << std::fixed << std::setprecision(2) << (min_dist * 1e15)
                << " fm)" << (moving_apart ? " ➡" : " ⬅") << " → dt reduced to " << std::scientific << new_dt << " s\n"
                << std::flush;
      last_proximity_log_time = now;
    }
  } else if (!is_proximity_slowed && prev_proximity_slowed) {
    // Transition to normal speed
    if (std::chrono::duration_cast<std::chrono::seconds>(now - last_proximity_log_time).count() >= 5) {
      double min_dist = std::sqrt(min_dist_sq);
      Vec3 rel_pos = ctx->particles[closest_idx2].pos - ctx->particles[closest_idx1].pos;
      Vec3 rel_vel = ctx->particles[closest_idx2].vel - ctx->particles[closest_idx1].vel;
      bool moving_apart = dot(rel_vel, rel_pos) > 0.0;

      std::cout << "✓ PROXIMITY SPEEDUP: " << ctx->particles[closest_idx1].short_name << "↔"
                << ctx->particles[closest_idx2].short_name << " particles now "
                << (moving_apart ? "> 5 fm" : "approaching") << " at " << std::scientific << std::setprecision(2)
                << min_dist << " m (" << std::fixed << std::setprecision(2) << (min_dist * 1e15) << " fm)"
                << (moving_apart ? " ➡" : " ⬅") << " → dt restored to " << std::scientific << new_dt << " s\n"
                << std::flush;
      last_proximity_log_time = now;
    }
  }
  prev_proximity_slowed = is_proximity_slowed;

  return new_dt;
}

}  // namespace

void physics_calc_thread(SimContext* ctx) {
  ctx->simulation_time = 0.0;
  initializeInteractionCache(*ctx);
  while (ctx->run_physics_calc_thread) {
    double sim_time = ctx->simulation_time;

    // Reset forces and update particle properties
    prepareParticlesForTimestep(ctx, sim_time);

    // Calculate all pairwise forces and find closest pair
    size_t closest_idx1 = 0;
    size_t closest_idx2 = 0;
    double min_dist_sq = calcAllPairForces(ctx, closest_idx1, closest_idx2);

    // Store proximity data for logging system
    ctx->min_particle_dist_sq = min_dist_sq;
    ctx->closest_particle_idx1 = closest_idx1;
    ctx->closest_particle_idx2 = closest_idx2;

    // Adjust timestep based on particle proximity
    double new_dt = calculateAdaptiveTimestep(ctx, min_dist_sq, closest_idx1, closest_idx2);
    ctx->time_step_duration.store(new_dt);

    // Update particle positions and velocities
    for (size_t particle_idx = 0; particle_idx < ctx->particles.size(); ++particle_idx) {
      auto& pa = ctx->particles[particle_idx];
      calcEnergyForParticle(pa, *ctx, new_dt);
    }

    enforceEscapeRadius(*ctx);

    sim_time += new_dt;
    ctx->simulation_time = sim_time;
    ctx->time_steps_this_frame++;
    ctx->n_time_steps++;
  }
}
