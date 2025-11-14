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
constexpr double CLAMP_TOTAL_ENERGY = 1e-9;  // Trial and error
constexpr double R0_POTENTIAL_WELL = 9e-14;  // Inside this radius, potential energy is zero
constexpr double BOHR_RADIUS = 5.29177210903e-11;       // meters
constexpr double DONT_ESCAPE_RADIUS = BOHR_RADIUS / 4;  // A cheat for digital errors of gaining energy.
constexpr double DONT_ESCAPE_RADIUS_SQ = DONT_ESCAPE_RADIUS * DONT_ESCAPE_RADIUS;

void triggerDebuggerBreak() {
#if defined(_MSC_VER)
  __debugbreak();
#elif defined(SIGTRAP)
  std::raise(SIGTRAP);
#else
  std::raise(SIGABRT);
#endif
}

void enforceEscapeRadius(SimContext &ctx) {
  for (size_t i = 0; i < ctx.particles.size(); ++i) {
    auto &pa = ctx.particles[i];
    if (magnitude_sq(pa.pos) > DONT_ESCAPE_RADIUS_SQ) {
      std::cout << "\tPARTICLE " << i << " EXCEEDED DON'T ESCAPE RADIUS. Setting velocity to zero.  Was: " << pa.vel
                << "\n";
      pa.vel = {0.0, 0.0, 0.0};
      pa.pos = normalize(pa.pos) * DONT_ESCAPE_RADIUS * 0.98;
    }
  }
}

static double prev_total_force[8][8];
static Vec3 prev_force_direction[8][8];

struct ParticleForceResult {
  Vec3 lorentz_f;
  Vec3 total_f_vec;
  double total_f_len;
};

struct ForcePairings {
  Particle *me;
  Particle *ot;       // Other
  size_t idx1, idx2;  // Same as me->index and ot->index.
  double dist;
  Vec3 e_force_vec;
  Vec3 dip_dip_f_vec;
  // double dip_dip_len;
  // Force due to my dipole field interacting with other moving charge, which creates a B field.
  Vec3 dipole_moving_charge_force;
  Vec3 B_total_from_ot_at_me;
};

// Static storage for force pair data - eliminates per-timestep allocation
// and makes data available for debugging/logging outside calcPairForces
static ForcePairings force_pairs[8][8][2];  // [particle_i][particle_j][0=i's view, 1=j's view]
static bool force_pairs_initialized[8][8] = {false};

struct ParticleForceChange {
  double force_change;
  double angle_change_deg;
};  // Set in calcForceChanges()

struct Thresh {
  double v_len;
  float planck_energy;
  bool reached_v_threshold;
  bool exceeded_planck_threshold;
};

void calcTotalForces(ForcePairings fp[2], ParticleForceResult forces[2]) {
  for (size_t i = 0; i < 2; i++) {
    forces[i].lorentz_f = fp[i].me->charge * cross(fp[i].me->vel, fp[i].B_total_from_ot_at_me);
    forces[i].total_f_vec =
        fp[i].e_force_vec + fp[i].dip_dip_f_vec + fp[i].dipole_moving_charge_force + forces[i].lorentz_f;
    forces[i].total_f_len = magnitude(forces[i].total_f_vec);
  }
}

void calcForceChanges(ForcePairings fp[], ParticleForceResult forces[], ParticleForceChange changes[]) {
  for (size_t i = 0; i < 2; i++) {
    size_t idx1 = fp[i].idx1;
    size_t idx2 = fp[i].idx2;
    double total_f_prev = prev_total_force[idx1][idx2];
    changes[i].force_change = ((forces[i].total_f_len - total_f_prev) / forces[i].total_f_len) * 100;

    Vec3 prev_dir = prev_force_direction[idx1][idx2];
    Vec3 curr_dir = normalize(forces[i].total_f_vec);
    double cos_angle = dot(prev_dir, curr_dir);
    double angle_change_rad = std::acos(cos_angle);
    changes[i].angle_change_deg = angle_change_rad * (180.0 / PI);
  }

  return;
}

// Logging threshold constants
constexpr double FORCE_CHANGE_THRESHOLD = 2.5;
constexpr double DIRECTION_CHANGE_THRESHOLD_DEG = 0.5;

struct LogTriggers {
  bool proximity_slowdown = false;
  bool velocity_threshold = false;
  bool planck_threshold = false;
  bool close_proximity = false;
  bool force_change = false;
  bool direction_change = false;
  bool continuation = false;

  // Format the trigger indicators as a prefix string
  std::string formatPrefix() const {
    std::ostringstream oss;
    oss << "[";
    if (proximity_slowdown) oss << "⏱️";
    if (velocity_threshold) oss << "🚀";
    if (planck_threshold) oss << "⚛️";
    if (close_proximity) oss << "📏";
    if (force_change) oss << "📊";
    if (direction_change) oss << "🔄";
    if (continuation) oss << "▶";
    oss << "] ";
    return oss.str();
  }
};

bool shouldLogPairAnomalies(ForcePairings fp[2], Thresh thresh[2], ParticleForceChange changes[2], SimContext *ctx,
                            LogTriggers &triggers) {
  static int continue_logging = 0;
  if (continue_logging > 0) {
    continue_logging -= 1;
    triggers.continuation = true;
    return true;
  }
  /*
  constexpr double VERY_CLOSE = 1 * FEMTOMETER;
  if (fp[0].dist < 2*FEMTOMETER)  // Lower the distance to decrease logging.
    return true;
  */

  if (ctx->proximity_slowdown_enabled) {
    triggers.proximity_slowdown = true;
    return true;
  }

  constexpr double FEMTOMETER = 1e-15;
  constexpr double CLOSE = 5 * FEMTOMETER;

  for (size_t i = 0; i < 2; i++) {
    if (thresh[i].reached_v_threshold && !fp[i].me->has_logged_v_threshold) {
      triggers.velocity_threshold = true;
      continue_logging = 128;
      return true;
    }
    if (thresh[i].exceeded_planck_threshold && !fp[i].me->has_logged_planck_threshold) {
      triggers.planck_threshold = true;
      continue_logging = 128;
      return true;
    }
    if (fp[i].dist < CLOSE) {
      triggers.close_proximity = true;
      if (std::fabs(changes[i].force_change) > FORCE_CHANGE_THRESHOLD) {
        triggers.force_change = true;
        continue_logging = 128;
        return true;
      }
      if (std::fabs(changes[i].angle_change_deg) > DIRECTION_CHANGE_THRESHOLD_DEG) {
        triggers.direction_change = true;
        continue_logging = 128;
        return true;
      }
    }
  }

  return false;
}

void formatThresholdWarnings(std::ostringstream &text, ForcePairings fp[2], Thresh thresh[2], SimContext *ctx) {
  for (size_t i = 0; i < 2; i++) {
    if (thresh[i].reached_v_threshold && !fp[i].me->has_logged_v_threshold) {
      fp[i].me->has_logged_v_threshold = true;
      ctx->request_interval_log.store(true);           // Trigger interval log when threshold reached
      if (ctx->io_manager) ctx->io_manager->notify();  // Wake up IO thread immediately
      std::ostringstream warning;
      warning << "\n🚨 SPEED THRESHOLD: " << fp[i].me->short_name << " reached " << std::fixed << std::setprecision(2)
              << (thresh[i].v_len / C * 100.0) << "% of speed of light"
              << " (v = " << std::scientific << std::setprecision(3) << thresh[i].v_len << " m/s)\n";
      text << warning.str();
      writePerParticleDetailLog(warning.str(), *fp[i].me);
    }
    if (thresh[i].exceeded_planck_threshold && !fp[i].me->has_logged_planck_threshold) {
      fp[i].me->has_logged_planck_threshold = true;
      ctx->request_interval_log.store(true);           // Trigger interval log when threshold reached
      if (ctx->io_manager) ctx->io_manager->notify();  // Wake up IO thread immediately
      std::ostringstream warning;
      warning << "\n⚛️  PLANCK THRESHOLD: " << fp[i].me->short_name << " exceeded quantum boundary (ℏ = " << std::fixed
              << std::setprecision(1) << thresh[i].planck_energy << "%)\n";
      text << warning.str();
      writePerParticleDetailLog(warning.str(), *fp[i].me);
    }
  }
}

void formatDetailedPairLog(std::ostringstream &text, ForcePairings fp[2], ParticleForceResult forces[2],
                           ParticleForceChange changes[2], Thresh thresh[2], const LogTriggers &triggers) {
  using std::fixed;
  using std::noshowpos;
  using std::scientific;
  using std::showpos;

  struct TempVars {
    double dist_trav;
    float q_perc;
    double force_pos_dot;
  } t[2];

  for (size_t i = 0; i < 2; i++) {
    t[i].dist_trav = fp[i].me->dist_traveled_prev_step;
    t[i].q_perc = (fp[i].me->charge / E_CHARGE) * 100.0f;
    // Calculate force direction relative to position (radial vs tangential)
    t[i].force_pos_dot = dot(normalize(fp[i].me->pos), normalize(forces[i].total_f_vec));
  }

  text.imbue(std::locale(""));

  // Add log trigger indicators at the start
  text << triggers.formatPrefix();

  text << fp[1].me->short_name << "↔" << fp[0].me->short_name << scientific << setprecision(3)
       << enable_plain_vec_format << " 👣 " << fp[1].dist;
  for (int i = 1; i >= 0; i--) {
    text << " ∿" << setw(7) << fixed << setprecision(3) << t[i].q_perc << "  🏎️"
         << (thresh[i].reached_v_threshold ? "🚀" : "") << setw(6) << (thresh[i].v_len / C)
         << "  ℏ " << (thresh[i].exceeded_planck_threshold ? "⚛️" : "") << fixed << setw(6) << setprecision(0)
         << thresh[i].planck_energy;
  }

  for (int i = 1; i >= 0; i--) {
    text << "  " << fp[i].me->short_name << scientific << setprecision(3) << " 💪" << forces[i].total_f_len
         << "  Δ∠" << (std::fabs(changes[i].angle_change_deg) > DIRECTION_CHANGE_THRESHOLD_DEG ? "🔄" : "")
         << fixed << setw(5) << changes[i].angle_change_deg << " °  ∠ " << fixed << showpos << t[i].force_pos_dot
         << noshowpos;
  }
  text << scientific << "  🧲" << magnitude(fp[1].dip_dip_f_vec) << "  ⚡ " << magnitude(fp[1].e_force_vec) << "  Dimo "
       << magnitude(fp[1].dipole_moving_charge_force) << " " << magnitude(fp[0].dipole_moving_charge_force) << "  🏃"
       << magnitude(forces[1].lorentz_f) << " " << magnitude(forces[0].lorentz_f);

}

inline std::string formatPerParticleLog(SimContext *ctx, ForcePairings fp, ParticleForceResult force,
                                        ParticleForceChange change, Thresh thresh, const LogTriggers &triggers) {
  using std::fixed;
  using std::noshowpos;
  using std::scientific;
  using std::setprecision;
  using std::setw;
  using std::showpos;

  double force_pos_dot = dot(normalize(fp.me->pos), normalize(force.total_f_vec));
  Vec3 r_me_to_ot = normalize(fp.ot->pos - fp.me->pos);

  std::ostringstream text;
  text.imbue(std::locale(""));  // Causes commas in the number of time steps.

  // Add log trigger indicators at the start
  text << triggers.formatPrefix();

  text << fp.me->short_name << "↔" << fp.ot->short_name << scientific << setprecision(3) << enable_plain_vec_format
       << " 👣 " << fp.dist << " ∿" << setw(7) << fixed << ((fp.me->charge / E_CHARGE) * 100.0f) << "  🏎️"
       << (thresh.reached_v_threshold ? "🚀" : "") << setw(6)
       << setprecision(1) << (thresh.v_len / C) << scientific << " ⮕" << fp.me->vel
       << "  ℏ " << (thresh.exceeded_planck_threshold ? "⚛️" : "")
       << fixed << setw(6) << setprecision(0)
       << thresh.planck_energy << scientific << setprecision(3) << enable_plain_vec_format << "  r "
       << magnitude(fp.me->pos) << " ⮕" << fp.me->pos << setprecision(3) << "  💪" << force.total_f_len << " ⮕ "
       << force.total_f_vec << "  Δ% " << (std::fabs(change.force_change) > FORCE_CHANGE_THRESHOLD ? "📊" : "")
       << fixed << setw(6) << setprecision(2) << change.force_change << "  Δ∠"
       << (std::fabs(change.angle_change_deg) > DIRECTION_CHANGE_THRESHOLD_DEG ? "🔄" : "")
       << fixed << setw(5) << change.angle_change_deg << " °"
       << "  ∠ " << fixed << showpos << force_pos_dot << noshowpos << scientific << setprecision(3) << "  🧲"
       << magnitude(fp.dip_dip_f_vec) << scientific << setprecision(2) << "  ⚡ " << magnitude(fp.e_force_vec)
       << "  Dimo " << magnitude(fp.dipole_moving_charge_force) << " ⮕" << fp.dipole_moving_charge_force << "  🏃"
       << magnitude(force.lorentz_f) << setprecision(1) << "  μ⮕" << (fp.me->magnet_dir * fp.me->magnet_strength)
       << "  r̂⮕" << r_me_to_ot << "  dt " << ctx->time_step_duration << "  " << std::setw(11)
       << ctx->n_time_steps;

  return text.str();
}

static bool did_we_log_this_step = false;

/*
    Had a problem with huge forces at close distances.
    Code does detail logging in that case.
    Issue minimized when implemented special relativity.
*/
void maybeLogPairDetailsWhenClose(SimContext *ctx, ForcePairings fp[2], ParticleForceResult forces[2]) {
  // Calculate total forces on each particle
  calcTotalForces(fp, forces);
  // std::array<ParticleForceResult, 2> forces = calcTotalForces(pfi);

  ParticleForceChange changes[2];
  // Calculate force changes from previous timestep
  if (ctx->n_time_steps != 0) {
    calcForceChanges(fp, forces, changes);
  }

  bool thres_reach_1st_time = false;
  Thresh thresh[2];
  for (size_t i = 0; i < 2; i++) {
    thresh[i].v_len = magnitude(fp[i].me->vel);
    thresh[i].planck_energy = calcAngularMomentumInPlanckUnits(fp[i].me->momentum, fp[i].me->pos);
    constexpr double SPEED_THRESHOLD = 0.95 * C;  // 95% of speed of light (m/s)
    constexpr float PLANCK_THRESHOLD = 50.0;
    thresh[i].reached_v_threshold = thresh[i].v_len >= SPEED_THRESHOLD;
    thresh[i].exceeded_planck_threshold = thresh[i].planck_energy > PLANCK_THRESHOLD;
    thres_reach_1st_time = thres_reach_1st_time || (thresh[i].reached_v_threshold && !fp[i].me->has_logged_v_threshold);
    thres_reach_1st_time =
        thres_reach_1st_time || (thresh[i].exceeded_planck_threshold && !fp[i].me->has_logged_planck_threshold);
  }

  // Determine if we should log and capture what triggered it
  LogTriggers triggers;
  bool should_log = shouldLogPairAnomalies(fp, thresh, changes, ctx, triggers);

  if (should_log) {
    did_we_log_this_step = true;
    // Change screenshot interval to 50ms when anomalies are detected
    ctx->screenshot_interval_ms.store(50);

    std::ostringstream text;

    // Format threshold warnings and update flags
    formatThresholdWarnings(text, fp, thresh, ctx);

    // Format detailed pair log with trigger indicators
    formatDetailedPairLog(text, fp, forces, changes, thresh, triggers);

    // Add escape velocity statistics
    EscapeVelocityStats esc = calcEscapeVelocityStats(*fp[0].me, *fp[1].me, fp[0].dist, forces[0].total_f_len);
    std::ostringstream esc_text;
    esc_text << std::scientific << setprecision(2) << "  KE " << esc.KE_rel << "  PE " << esc.PE_eff
        << "  KE/PE " << std::fixed << setprecision(1) << esc.energy_ratio
        << (esc.can_escape ? " ✓" : " ✗") << "   dt " << std::scientific << ctx->time_step_duration << "  " << setw(11)
        << ctx->n_time_steps << "\n";
    text << esc_text.str();

    // Write to detailed log file
    writePhysicsDetailedLog(text.str(), *ctx);

    // Write to console if threshold crossed
    if (thres_reach_1st_time) {
      cout << text.str() << "\n";
    }

    // Each particle's specific information
    for (size_t i = 0; i < 2; i++) {
      std::string p_info = formatPerParticleLog(ctx, fp[i], forces[i], changes[i], thresh[i], triggers);
      p_info += esc_text.str();
      writePerParticleDetailLog(p_info, *fp[i].me);
    }
  } else {
    if (!did_we_log_this_step && ctx->screenshot_interval_ms == 50) {
      ctx->screenshot_interval_ms.store(800);
    }
  }
}

void maybeLogPairDetails(SimContext *ctx, ForcePairings fp[2]) {
  ParticleForceResult forces[2];

  if (ctx->particles.size() > 8) return;

  constexpr double INTERESTING_CLOSE_DISTANCE = 2e-14;

  if (fp[0].dist < INTERESTING_CLOSE_DISTANCE || magnitude(fp[0].dip_dip_f_vec) > 1.0) {
    maybeLogPairDetailsWhenClose(ctx, fp, forces);  // Sets forces array.
  } else {
    calcTotalForces(fp, forces);  // Sets forces array.
  }

  // Update force history for next comparison
  for (size_t i = 0; i < 2; i++) {
    size_t idx1 = fp[i].idx1;
    size_t idx2 = fp[i].idx2;
    prev_total_force[idx1][idx2] = forces[i].total_f_len;
    prev_force_direction[idx1][idx2] = normalize(forces[i].total_f_vec);
  }
}

// Get force pairings from static storage, initializing particle pointers on first call
ForcePairings *initAndGetForcePairings(size_t i, size_t j, Particle &p1, Particle &p2, double dist_len_safe,
                                       Vec3 e_force_vec) {
  ForcePairings *fp = force_pairs[i][j];

  // Initialize particle pointers only on first call
  if (!force_pairs_initialized[i][j]) {
    fp[0].me = &p1;
    fp[0].ot = &p2;
    fp[1].me = &p2;
    fp[1].ot = &p1;
    fp[0].idx1 = i;
    fp[0].idx2 = j;
    fp[1].idx1 = j;
    fp[1].idx2 = i;
    force_pairs_initialized[i][j] = true;
  }

  // Update values each timestep
  fp[0].dist = dist_len_safe;
  fp[1].dist = dist_len_safe;
  fp[0].e_force_vec = e_force_vec * -1;
  fp[1].e_force_vec = e_force_vec;

  return fp;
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
double calcPairForces(Particle &p1, Particle &p2, SimContext *ctx, size_t i, size_t j) {
  Vec3 dist_vec = p2.pos - p1.pos;
  double distance_len_sq = magnitude_sq(dist_vec);

  /*
      ELECTRIC FORCE (Coulomb force between instantaneous particle charges)
  */
  // Ugly hack.  Would be nice if simulation could handle it with smaller values, or without.
  constexpr double FORCE_SOFTENING_FACTOR_SQ = 1e-16 * 1e-16;
  double dist_len_sq_safe = distance_len_sq + FORCE_SOFTENING_FACTOR_SQ;
  double dist_len_safe = std::sqrt(dist_len_sq_safe);
  Vec3 unit_dist_vec_from_p1_to_p2 = dist_vec / dist_len_safe;

  // - = attractive force
  double e_force_scalar = (K_COULOMB * p1.charge * p2.charge) / dist_len_sq_safe;
  Vec3 e_force_vec = unit_dist_vec_from_p1_to_p2 * e_force_scalar;

  p1.e_force -= e_force_vec;
  p2.e_force += e_force_vec;

  ForcePairings *fp;
  if (ctx->particles.size() <= 8) {
    // Get static force pairings array (initialized on first call, updated each timestep)
    fp = initAndGetForcePairings(i, j, p1, p2, dist_len_safe, e_force_vec);
  } else {
    cout << "force pairing array handles up to max 8 particles.";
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

  fp[1].dip_dip_f_vec = net_dipole_components * dipole_force_prefactor;
  fp[0].dip_dip_f_vec = -1 * fp[1].dip_dip_f_vec;

  p1.dipole_dipole_force += fp[0].dip_dip_f_vec;
  p2.dipole_dipole_force += fp[1].dip_dip_f_vec;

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
  fp[1].dipole_moving_charge_force =
      (mu2_cross_v1 - 3.0 * mu2_cross_v1_dot_rhat * unit_dist_vec_from_p1_to_p2) * charge_field_coeff_p1;

  // Force on p1's dipole from p2's moving charge B-field
  Vec3 unit_vec_from_p2_to_p1 = -1.0 * unit_dist_vec_from_p1_to_p2;
  Vec3 mu1_cross_v2 = cross(p1_dipole_moment, p2.vel);
  double mu1_cross_v2_dot_rhat = dot(mu1_cross_v2, unit_vec_from_p2_to_p1);
  double charge_field_coeff_p2 = K_MAGNETIC * p2.charge * inverse_softened_distance_cubed;
  fp[0].dipole_moving_charge_force =
      (mu1_cross_v2 - 3.0 * mu1_cross_v2_dot_rhat * unit_vec_from_p2_to_p1) * charge_field_coeff_p2;

  p2.dipole_with_moving_charge_forces += fp[1].dipole_moving_charge_force;
  p1.dipole_with_moving_charge_forces += fp[0].dipole_moving_charge_force;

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
  fp[1].B_total_from_ot_at_me = B_dipole_from_p1_at_p2 + B_biot_savart_from_p1_at_p2;
  p2.B_field += fp[1].B_total_from_ot_at_me;

  // B-field at p1's location from p2's dipole
  double p2_moment_dot_rhat_at_p1 = dot(p2_dipole_moment, unit_vec_from_p2_to_p1);
  Vec3 dipole_field_projection_from_p2 = 3.0 * p2_moment_dot_rhat_at_p1 * unit_vec_from_p2_to_p1;
  Vec3 B_dipole_from_p2_at_p1 =
      (K_MAGNETIC / softened_distance_cubed) * (dipole_field_projection_from_p2 - p2_dipole_moment);

  // B-field at p1's location from p2's moving charge (Biot-Savart)
  Vec3 B_biot_savart_from_p2_at_p1 =
      (K_MAGNETIC * p2.charge / dist_len_sq_safe) * cross(p2.vel, unit_vec_from_p2_to_p1);

  // Total B-field at p1 from p2 (both dipole and moving charge contributions)
  fp[0].B_total_from_ot_at_me = B_dipole_from_p2_at_p1 + B_biot_savart_from_p2_at_p1;
  p1.B_field += fp[0].B_total_from_ot_at_me;

  // Track nearest neighbor for each particle (for escape velocity logging)
  if (distance_len_sq < p1.nearest_neighbor_dist_sq) {
    p1.nearest_neighbor_dist_sq = distance_len_sq;
    p1.nearest_neighbor_idx = j;
  }
  if (distance_len_sq < p2.nearest_neighbor_dist_sq) {
    p2.nearest_neighbor_dist_sq = distance_len_sq;
    p2.nearest_neighbor_idx = i;
  }

  // Log details near singularities
  maybeLogPairDetails(ctx, fp);
  return distance_len_sq;
}

void applyEnergyClamping(Particle &pa, SimContext &ctx) {
  return;
  if (pa.type == ELECTRON) {
    // Relativistic energy calculations and clamping
    double ke = calcRelativisticKineticEnergy(pa.momentum, pa.mass);
    double total_energy = ke;
    double pe = 0;
    double r = magnitude(pa.pos);
    if (r > R0_POTENTIAL_WELL) {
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
          pa.clamped = true;
          logEnergyClamp(ctx, pa, total_energy, ke, pe, old_vel);
        }
      }
    }
  }
}

void calcEnergyForParticle(Particle &pa, SimContext &ctx, double dt) {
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
    triggerDebuggerBreak();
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
    triggerDebuggerBreak();
  }

  // Update position
  pa.prev_pos = pa.pos;
  Vec3 dist = pa.vel * dt;
  pa.pos = pa.pos + dist;
  Vec3 actual_dist = pa.pos - pa.prev_pos;

  // Set a flag when position wasn't updated because lack of precision.  Causes: dt too small and or velocity too small.
  double expected_dist_len = magnitude(dist);
  double actual_dist_len = magnitude(actual_dist);
  pa.dist_traveled_prev_step = actual_dist_len;
  pa.dist_traveled_since_last_log += actual_dist_len;
  pa.precision_loss_prev_step = expected_dist_len > 1e-30 && actual_dist_len == 0.0;
  if (pa.precision_loss_prev_step) {
    pa.precision_loss_since_last_log = true;  // Sticky flag - only cleared by interval logger
  }

  applyEnergyClamping(pa, ctx);
}

/**
 * Reset force accumulators and update particle properties for the next timestep
 */
void prepareParticlesForTimestep(SimContext *ctx, double sim_time) {
  double current_phase = 0.0;

  for (auto &pa : ctx->particles) {
    pa.e_force = {0, 0, 0};
    pa.dipole_with_moving_charge_forces = {0, 0, 0};
    pa.e_force_from_elctrns = {0, 0, 0};
    pa.e_force_from_protons = {0, 0, 0};
    pa.B_field = {0, 0, 0};
    pa.dipole_dipole_force = {0, 0, 0};
    current_phase = 2.0 * PI * pa.frequency * sim_time + pa.phase_offset;
    pa.charge = pa.base_charge * (1.0 + cos(current_phase));
    pa.magnet_strength = pa.base_magnet * (1.0 + cos(current_phase + PI));
    pa.prev_total_force = pa.total_force;
    // Initialize nearest neighbor tracking for this timestep
    pa.nearest_neighbor_dist_sq = std::numeric_limits<double>::max();
  }
}

/**
 * Calculate all pairwise forces between particles
 * Returns the minimum distance squared and indices of closest pair
 */
double calculateAllPairwiseForces(SimContext *ctx, size_t &closest_idx1, size_t &closest_idx2) {
  double min_dist_sq = std::numeric_limits<double>::max();
  closest_idx1 = 0;
  closest_idx2 = 0;
  did_we_log_this_step = false;

  for (size_t i = 0; i < ctx->particles.size(); ++i) {
    for (size_t j = i + 1; j < ctx->particles.size(); ++j) {
      auto &p1 = ctx->particles[i];
      auto &p2 = ctx->particles[j];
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
double calculateAdaptiveTimestep(SimContext *ctx, double min_dist_sq,
                                  size_t closest_idx1, size_t closest_idx2) {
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
                << (very_close ? "< 0.5 fm" : "< 5 fm and moving apart")
                << " at " << std::scientific << std::setprecision(2) << min_dist << " m ("
                << std::fixed << std::setprecision(2) << (min_dist * 1e15) << " fm)"
                << (moving_apart ? " ➡" : " ⬅")
                << " → dt reduced to " << std::scientific << new_dt << " s\n"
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
                << (moving_apart ? "> 5 fm" : "approaching")
                << " at " << std::scientific << std::setprecision(2) << min_dist << " m ("
                << std::fixed << std::setprecision(2) << (min_dist * 1e15) << " fm)"
                << (moving_apart ? " ➡" : " ⬅")
                << " → dt restored to " << std::scientific << new_dt << " s\n"
                << std::flush;
      last_proximity_log_time = now;
    }
  }
  prev_proximity_slowed = is_proximity_slowed;

  return new_dt;
}

}  // namespace

void physics_calc_thread(SimContext *ctx) {
  ctx->simulation_time = 0.0;
  while (ctx->run_physics_calc_thread) {
    double sim_time = ctx->simulation_time;

    // Reset forces and update particle properties
    prepareParticlesForTimestep(ctx, sim_time);

    // Calculate all pairwise forces and find closest pair
    size_t closest_idx1 = 0;
    size_t closest_idx2 = 0;
    double min_dist_sq = calculateAllPairwiseForces(ctx, closest_idx1, closest_idx2);

    // Store proximity data for logging system
    ctx->min_particle_dist_sq = min_dist_sq;
    ctx->closest_particle_idx1 = closest_idx1;
    ctx->closest_particle_idx2 = closest_idx2;

    // Adjust timestep based on particle proximity
    double new_dt = calculateAdaptiveTimestep(ctx, min_dist_sq, closest_idx1, closest_idx2);
    ctx->time_step_duration.store(new_dt);

    // Update particle positions and velocities
    for (size_t particle_idx = 0; particle_idx < ctx->particles.size(); ++particle_idx) {
      auto &pa = ctx->particles[particle_idx];
      calcEnergyForParticle(pa, *ctx, new_dt);
    }

    enforceEscapeRadius(*ctx);

    sim_time += new_dt;
    ctx->simulation_time = sim_time;
    ctx->time_steps_this_frame++;
    ctx->n_time_steps++;
  }
}
