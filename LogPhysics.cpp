#include "LogPhysics.h"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <csignal>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <locale>
#include <sstream>
#include <string>
#include <system_error>
#include <vector>

#include "Constants.h"
#include "IOManager.h"
#include "Physics.h"
#include "Vector.h"

constexpr double PLANCK = 1.054571817e-34;  // Joules per second
// Inside of this radius we don't consider mgh.  Inside of this radius, potential energy is zero.
// To do: Make this variable based on number of particles.
constexpr double R0_POTENTIAL_WELL = 9e-14;  // Like mgh , height is based on the radius of the planet.
constexpr double CLAMP_TOTAL_ENERGY = 1e-9;  // Trial and error

// Internal structures used only within LogPhysics.cpp
struct EscapeVelocityStats {
  double v_relative;
  double KE_rel;
  double PE_eff;
  bool moving_apart;
  bool can_escape;
  double energy_ratio;
};

struct ParticleForceResult {
  Vec3 lorentz_f;
  Vec3 total_f_vec;
  double total_f_len;
};

// Forward declarations for internal logging functions
static void writePhysicsDetailedLog(const std::string& text, SimContext& ctx);
static void writePerParticleLog(const std::string& line, const Particle& particle);
static void writePerParticleDetailLog(const std::string& line, const Particle& particle);

// Helper to format a double with single-digit exponent when possible
static std::string format_exp(double val) {
  std::ostringstream oss;
  oss << std::scientific << std::setprecision(1) << val;
  std::string str = oss.str();
  size_t e_pos = str.find('e');
  if (e_pos != std::string::npos && e_pos + 2 < str.length()) {
    if (str[e_pos + 2] == '0') {
      str.erase(e_pos + 2, 1);
    }
  }
  return str;
}

/**
 * Calculate angular momentum in units of ℏ (reduced Planck constant)
 * Returns (L / ℏ) * 100% where L = |pa| × |r| (relativistic momentum × position)
 */
float calcAngularMomentumInPlanckUnits(const Vec3& momentum, const Vec3& position) {
  double L = magnitude(momentum) * magnitude(position);
  return static_cast<float>((L / PLANCK) * 100.0);
}

/**
 * Calculate escape velocity statistics for a particle pair
 *
 * @param p1 First particle
 * @param p2 Second particle
 * @param distance Distance between particles (m)
 * @param force_mag Total force magnitude on p1 (N)
 * @return EscapeVelocityStats structure with all escape velocity data
 */
EscapeVelocityStats calcEscapeVelocityStats(const Particle& p1, const Particle& p2, double distance, double force_mag) {
  EscapeVelocityStats stats;
  /*
  For a particle to escape, its kinetic energy must equal (or exceed) the potential energy:
  KE ≥ PE
  (1/2)mv² ≥ ∫F dr

  For a force that goes as F ~ 1/r² (like Coulomb force), the potential energy is:
  PE = ∫F dr = ∫(k/r²)dr = k/r

  Since F = k/r² at the current position, we have k = F·r², so:
  PE = F·r²/r = F·r

  Setting KE = PE: (1/2)mv² = F·r
  Solving for v:   v_escape = sqrt(2·F·r/m)

  Why Reduced Mass?
  For a two-body problem (both particles moving), we use reduced mass μ = (m₁·m₂)/(m₁+m₂) because the
  kinetic energy of the system in the center-of-mass frame is: KE_total = (1/2)μ·v_rel²
  */

  // Calculate relative velocity (for logging purposes)
  Vec3 rel_vel = p1.vel - p2.vel;
  stats.v_relative = magnitude(rel_vel);

  // Calculate reduced mass: μ = (m1 * m2) / (m1 + m2)
  double reduced_mass = (p1.mass * p2.mass) / (p1.mass + p2.mass);

  // Calculate relativistic kinetic energy using momentum-based formula (more stable)
  // Use relative momentum: p_rel = p1 - p2
  // Then: KE = √(p_rel²c² + μ²c⁴) - μc²
  Vec3 rel_momentum = p1.momentum - p2.momentum;
  stats.KE_rel = calcRelativisticKineticEnergy(rel_momentum, reduced_mass);

  // Calculate effective potential energy: PE = F·r
  stats.PE_eff = force_mag * distance;

  // Check if particles are moving apart
  Vec3 rel_pos = p2.pos - p1.pos;  // Vector from p1 to p2
  stats.moving_apart = dot(rel_vel, rel_pos) > 0.0;

  // Can escape if KE >= PE AND moving apart
  stats.can_escape = (stats.KE_rel >= stats.PE_eff) && stats.moving_apart;
  stats.energy_ratio = stats.KE_rel / stats.PE_eff;

  return stats;
}

namespace {
constexpr const char* PHYSICS_LOG_DIR = "logs";

void ensureLogDirectoryExists() {
  static bool initialized = false;
  if (initialized) return;
  std::error_code ec;
  std::filesystem::create_directories(PHYSICS_LOG_DIR, ec);
  initialized = true;
}

// Generate a single timestamp for all log files in this simulation run
const std::string& getLogTimestamp() {
  static const std::string timestamp = []() {
    auto now = std::chrono::system_clock::now();
    std::time_t time_now = std::chrono::system_clock::to_time_t(now);
    std::tm tm_buf;
#if defined(_WIN32)
    localtime_s(&tm_buf, &time_now);
    std::tm* tm_ptr = &tm_buf;
#else
    localtime_r(&time_now, &tm_buf);
    std::tm* tm_ptr = &tm_buf;
#endif
    std::ostringstream oss;
    oss << std::put_time(tm_ptr, "%Y%m%d-%H%M%S");
    return oss.str();
  }();
  return timestamp;
}

std::string makePhysicsLogFilename() {
  ensureLogDirectoryExists();
  std::ostringstream oss;
  oss << getLogTimestamp() << ".log";
  std::filesystem::path log_path = std::filesystem::path(PHYSICS_LOG_DIR) / oss.str();
  return log_path.string();
}

std::ofstream& intervalLogStream() {
  static const std::string log_filename = []() {
    std::string base_filename = makePhysicsLogFilename();
    std::filesystem::path base_path = base_filename;
    std::filesystem::path interval_path = base_path.parent_path() / ("interval-" + base_path.filename().string());
    return interval_path.string();
  }();
  static std::ofstream log_file(log_filename, std::ios::out | std::ios::trunc);
  return log_file;
}

std::ofstream& physicsDetailedLogStream() {
  static const std::string detailed_filename = []() {
    std::string base_filename = makePhysicsLogFilename();
    std::filesystem::path base_path = base_filename;
    std::filesystem::path detailed_path =
        base_path.parent_path() / ("detailed-" + base_path.stem().string() + base_path.extension().string());
    return detailed_path.string();
  }();
  static std::ofstream detailed_log(detailed_filename, std::ios::out | std::ios::trunc);
  return detailed_log;
}

void writeAllParticleLog(const std::string& text) {
  auto& stream = intervalLogStream();
  if (!stream.is_open()) return;
  stream << text;
  stream.flush();
}

const std::filesystem::path& particleLogBaseDir() {
  static const std::filesystem::path dir = []() {
    ensureLogDirectoryExists();
    std::filesystem::path particle_dir = std::filesystem::path(PHYSICS_LOG_DIR) / "particles";
    std::error_code ec;
    std::filesystem::create_directories(particle_dir, ec);
    return particle_dir;
  }();
  return dir;
}

std::ofstream& perParticleLogStream(const Particle& particle) {
  static std::vector<std::ofstream> streams;
  static std::vector<bool> stream_initialized;

  const std::size_t idx = particle.index;
  if (idx >= streams.size()) {
    streams.resize(idx + 1);
    stream_initialized.resize(idx + 1, false);
  }

  if (!stream_initialized[idx]) {
    std::filesystem::path file_path = particleLogBaseDir();
    file_path /= (std::string(particle.type == ELECTRON ? "e" : "p") + std::to_string(particle.index) + "-" +
                  getLogTimestamp() + ".log");
    streams[idx].open(file_path, std::ios::out | std::ios::trunc);
    stream_initialized[idx] = true;
  }

  return streams[idx];
}

std::ofstream& perParticleDetailLogStream(const Particle& particle) {
  static std::vector<std::ofstream> detail_streams;
  static std::vector<bool> detail_stream_initialized;

  const std::size_t idx = particle.index;
  if (idx >= detail_streams.size()) {
    detail_streams.resize(idx + 1);
    detail_stream_initialized.resize(idx + 1, false);
  }

  if (!detail_stream_initialized[idx]) {
    std::filesystem::path file_path = particleLogBaseDir();
    file_path /= (std::string(particle.type == ELECTRON ? "e" : "p") + std::to_string(particle.index) + "-detail-" +
                  getLogTimestamp() + ".log");
    detail_streams[idx].open(file_path, std::ios::out | std::ios::trunc);
    detail_stream_initialized[idx] = true;
  }

  return detail_streams[idx];
}

// ============================================================================
// Logging Helper Functions (refactored from intervalLogging)
// ============================================================================

static std::ostringstream cons_line_g;
static std::ostringstream file_line_g;  // _g = global

void appendLines(std::string append_text) {
  cons_line_g << append_text;
  file_line_g << append_text;
}

void logParticleHeader(const Particle& pa, size_t idx) {
  // Add newline every 4 particles for readability
  if (idx % 4 == 0 && idx != 0) {
    file_line_g << "\n";
    std::cout << "\n";
  }

  float charge_percent = (pa.charge / E_CHARGE) * 100.0f;
  std::ostringstream header;
  header << pa.short_name << std::fixed << std::setw(4) << std::setprecision(0) << charge_percent << "%";

  appendLines(header.str());
}

void logForces(const Particle& pa, bool show_vec_details) {
  auto append_force_entry = [&](const std::string& label, const Vec3& vec, bool log_vec_to_file = true) -> double {
    double vec_len = magnitude(vec);
    std::string len_str = format_exp(vec_len);
    file_line_g << " " << label << " " << len_str;
    if (log_vec_to_file) {
      file_line_g << " ⮕" << enable_compact_vec_format << vec;
    }
    cons_line_g << " " << label << " " << len_str;
    if (show_vec_details) {
      cons_line_g << " ⮕" << enable_compact_vec_format << vec;
    }
    return vec_len;
  };

  // Log total force and its angle
  double total_force_len = append_force_entry("💪", pa.total_force);

  if (total_force_len > 1e-24) {
    constexpr double RAD_TO_DEG = 180.0 / PI;
    double xy_plane_len = std::hypot(pa.total_force[0], pa.total_force[1]);
    double azimuth_deg = std::atan2(pa.total_force[1], pa.total_force[0]) * RAD_TO_DEG;
    double elevation_deg = std::atan2(pa.total_force[2], xy_plane_len) * RAD_TO_DEG;

    std::ostringstream angles;
    angles << std::fixed << std::setprecision(0) << " ang " << std::setw(4) << azimuth_deg << "/" << std::setw(4)
           << elevation_deg << std::scientific << std::setprecision(1);
    file_line_g << angles.str();
    if (show_vec_details) cons_line_g << angles.str();
  } else {
    file_line_g << " ang  ---/ ---";
    if (show_vec_details) cons_line_g << " ang  ---/ ---";
  }

  // Log Coulomb force details
  append_force_entry("⚡", pa.electric_force_log);

  // Log magnetic force details
  append_force_entry("🧲", pa.dipole_dipole_force_log);
  append_force_entry("dimo", pa.dipole_with_moving_charge_forces_log, false);  // Magnitude only
  append_force_entry("🏃", pa.lorentz_force_log, false);                       // Magnitude only
}

void logPosAndRadius(const Particle& pa) {
  std::ostringstream pos_vel_stream;
  pos_vel_stream << std::scientific << "  🏎️ " << std::setprecision(2) << format_exp(magnitude(pa.vel))
                 << (pa.precision_loss_since_last_log ? " ε" : "  ") << " r " << format_exp(magnitude(pa.pos));

  appendLines(pos_vel_stream.str());
}

void logEnergy(Particle& pa, size_t idx, SimContext& ctx, double& total_ke, double& total_pe, double& total_energy,
               double& curr_highest_energy, size_t& curr_highest_energy_idx) {
  // Calculate angular momentum in units of ℏ (using relativistic momentum)
  float planck = calcAngularMomentumInPlanckUnits(pa.momentum, pa.pos);

  double pe = 0.0;
  // Relativistic kinetic energy: KE = √(p²c² + m²c⁴) - mc²
  double ke = calcRelativisticKineticEnergy(pa.momentum, pa.mass);

  // Check for NaN in kinetic energy calculation
  if (std::isnan(ke)) {
    std::cerr << "\n\n*** ERROR: NaN detected in kinetic energy calculation for particle " << pa.short_name
              << " (index " << idx << ") ***\n";
    std::cerr << "    Position: " << pa.pos << "\n";
    std::cerr << "    Velocity: " << pa.vel << "\n";
    std::cerr << "    Momentum: " << pa.momentum << "\n";
    std::cerr << "    Mass: " << pa.mass << "\n";
    std::cerr << "    Stopping simulation.\n\n" << std::flush;

    // Stop the physics thread (will take effect after logging completes)
    ctx.run_physics_calc_thread = false;
    ctx.should_save_error_screenshot = true;
  }

  total_ke += ke;

  // Check if total_ke became NaN after accumulation
  if (std::isnan(total_ke) && !std::isnan(ke)) {
    std::cerr << "\n\n*** ERROR: total_ke became NaN after adding particle " << pa.short_name << " (index " << idx
              << ") ***\n";
    std::cerr << "    KE for this particle: " << ke << "\n";
    std::cerr << "    Stopping simulation.\n\n" << std::flush;

    ctx.run_physics_calc_thread = false;
    ctx.should_save_error_screenshot = true;
  }

  double dist_from_center = magnitude(pa.pos);
  if (pa.type == ELECTRON && dist_from_center > R0_POTENTIAL_WELL) {
    // Use average charge, otherwise total energy fluctuation makes it difficult to
    // validate theory that total energy rises due to digital simulation error.
    pe = (K_COULOMB * E_CHARGE * ctx.sum_of_proton_charges) * (1 / R0_POTENTIAL_WELL - 1 / dist_from_center);
    total_pe += pe;
  }

  double energy = pe + ke;
  total_energy += energy;

  if (energy > curr_highest_energy && pa.type == ELECTRON) {
    curr_highest_energy = energy;
    curr_highest_energy_idx = idx;
  }

  std::ostringstream e_os;
  e_os << std::setprecision(2) << std::scientific << " ke " << ke << " pe " << pe << " te " << energy
       << (pa.clamped ? " >" : "  ") << " ℏ " << std::fixed << std::setw(4) << std::setprecision(0) << planck
       << std::scientific << std::setprecision(1);

  file_line_g << e_os.str();
  cons_line_g << e_os.str();
  pa.clamped = false;
}

void logParticleProximity(const Particle& pa, size_t idx, SimContext& ctx, size_t prev_highest_energy_idx, int n_logs) {
  // Use pre-calculated nearest neighbor data from physics thread
  size_t nearest_idx = pa.nearest_neighbor_idx;
  double min_dist_sq = pa.nearest_neighbor_dist_sq_log;  // Use logging version to avoid race condition
  double distance = std::sqrt(min_dist_sq);

  // Energy highlight marker
  std::ostringstream highlight;
  highlight << (idx == prev_highest_energy_idx ? " 🚀 " : "    ");
  appendLines(highlight.str());

  // Nearest neighbor info
  std::ostringstream near_info;
  near_info << " 👣" << std::setprecision(2) << std::setw(7) << distance << " to "
            << ctx.particles[nearest_idx].type_str + std::to_string(nearest_idx);
  appendLines(near_info.str());

  // Angle between position and velocity
  std::ostringstream angle_value;
  angle_value << " ∠" << std::setprecision(1) << std::setw(6) << dot(pa.pos, pa.vel);
  appendLines(angle_value.str());

  // Log count
  std::ostringstream log_count;
  log_count << " n" << std::setw(4) << n_logs;
  appendLines(log_count.str());

  // If particles are closer than ESCAPE_VEL_LOG_THRESHOLD, log escape velocity statistics
  if (distance < ESCAPE_VEL_LOG_THRESHOLD) {
    const Particle& neighbor = ctx.particles[nearest_idx];

    // Calculate escape velocity statistics using shared helper function
    double force_mag = magnitude(pa.total_force);
    EscapeVelocityStats esc = calcEscapeVelocityStats(pa, neighbor, distance, force_mag);

    // Check for NaN in escape velocity stats (indicates superluminal velocity)
    if (std::isnan(esc.KE_rel)) {
      ctx.run_physics_calc_thread = false;
      ctx.should_save_error_screenshot = true;
    }

    // Log escape statistics
    std::ostringstream esc_vel_info;
    esc_vel_info << "  KE " << std::scientific << std::setprecision(2) << esc.KE_rel << "  PE " << esc.PE_eff
                 << "  v r " << esc.v_relative << " (" << std::fixed << std::setprecision(3) << (esc.v_relative / C)
                 << "c)"
                 << "  ratio " << std::setprecision(1) << esc.energy_ratio << (esc.can_escape ? " ✓ESC " : " BOUND");
    appendLines(esc_vel_info.str());
  }
  appendLines("\n");
}

// Log simulation summary
void logSummary(SimContext& ctx, int current_log_interval_ms, double total_ke, double total_pe, double total_energy,
                int n_logs) {
  static int prev_detailed_logs = 0;
  static long prev_logged_step_count = 0;

  const auto now = std::chrono::steady_clock::now();
  double elapsed_seconds = std::chrono::duration<double>(now - ctx.start_time).count();
  long total_steps = ctx.n_time_steps.load();
  long delta_steps = total_steps - prev_logged_step_count;
  prev_logged_step_count = total_steps;

  // Calculate max distance from origin
  double max_r = 0.0;
  for (const auto& p : ctx.particles) {
    double r = magnitude(p.pos);
    if (r > max_r) max_r = r;
  }

  // Check for NaN in summary totals
  if (std::isnan(total_ke) || std::isnan(total_pe) || std::isnan(total_energy)) {
    std::cerr << "\n\n*** ERROR: NaN detected in energy totals ***\n";
    std::cerr << "    total_ke: " << total_ke << "\n";
    std::cerr << "    total_pe: " << total_pe << "\n";
    std::cerr << "    total_energy: " << total_energy << "\n";
    std::cerr << "    Stopping simulation.\n\n" << std::flush;

    ctx.run_physics_calc_thread = false;
    ctx.should_save_error_screenshot = true;
  }

  std::ostringstream summary;
  summary.imbue(std::locale(""));  // Enable thousands separator for readability

  summary << "   ke " << std::setprecision(1) << std::scientific << total_ke << "  pe " << total_pe << "  total e "
          << std::setprecision(2) << total_energy << "  r " << max_r;
  summary << "   sim time: " << ctx.simulation_time << std::scientific << std::setprecision(2) << "  dt "
          << ctx.time_step_duration.load() << "  Elapsed " << std::fixed << std::setprecision(0) << elapsed_seconds
          << " s"
          << "   n" << std::setw(5) << n_logs << "  ▄▆█ " << total_steps << " Δ " << delta_steps << "  detailed logs "
          << (ctx.num_detailed_file_logs - prev_detailed_logs);

  if (current_log_interval_ms != DEFAULT_LOG_INTERVAL_MS) {
    summary << " interval " << current_log_interval_ms << " ms";
  }

  prev_detailed_logs = ctx.num_detailed_file_logs;
  summary << "\n";

  std::string summary_text = summary.str();
  writeAllParticleLog(summary_text);
  std::cout << summary_text << std::flush;
}

static ParticleInteraction interaction_cache[MAX_CACHED_PARTICLES][MAX_CACHED_PARTICLES][2];
static bool interaction_cache_initialized[MAX_CACHED_PARTICLES][MAX_CACHED_PARTICLES] = {};
static double prev_total_force[MAX_CACHED_PARTICLES][MAX_CACHED_PARTICLES];
static Vec3 prev_force_direction[MAX_CACHED_PARTICLES][MAX_CACHED_PARTICLES];

struct ParticleForceChange {
  double force_change;
  double angle_change_deg;
};

struct Thresh {
  double v_len;
  float planck_energy;
  bool reached_v_threshold;
  bool exceeded_planck_threshold;
};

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

  std::string formatPrefix() const {
    std::ostringstream oss;
    oss << "[";
    oss << (proximity_slowdown ? "⏱️" : "  ");
    oss << (velocity_threshold ? "🚀" : "  ");
    oss << (planck_threshold ? "⚛️" : "  ");
    oss << (close_proximity ? "📏" : "  ");
    oss << (force_change ? "📊" : "  ");
    oss << (direction_change ? "🔄" : "  ");
    oss << (continuation ? "▶" : " ");
    oss << "] ";
    return oss.str();
  }
};

void calcTotalForces(ParticleInteraction interaction[2], ParticleForceResult forces[2]) {
  for (size_t i = 0; i < 2; i++) {
    forces[i].lorentz_f = interaction[i].me->charge * cross(interaction[i].me->vel, interaction[i].B_total_from_ot_at_me);
    forces[i].total_f_vec =
        interaction[i].e_force_vec + interaction[i].dip_dip_f_vec + interaction[i].dipole_moving_charge_force + forces[i].lorentz_f;
    forces[i].total_f_len = magnitude(forces[i].total_f_vec);
  }
}

void calcForceChanges(ParticleInteraction interaction[2], ParticleForceResult forces[2], ParticleForceChange changes[2]) {
  for (size_t i = 0; i < 2; i++) {
    size_t idx1 = interaction[i].idx1;
    size_t idx2 = interaction[i].idx2;
    double total_f_prev = prev_total_force[idx1][idx2];
    changes[i].force_change = ((forces[i].total_f_len - total_f_prev) / forces[i].total_f_len) * 100;

    Vec3 prev_dir = prev_force_direction[idx1][idx2];
    Vec3 curr_dir = normalize(forces[i].total_f_vec);
    double cos_angle = dot(prev_dir, curr_dir);
    double angle_change_rad = std::acos(cos_angle);
    changes[i].angle_change_deg = angle_change_rad * (180.0 / PI);
  }
}

bool shouldLog(ParticleInteraction interaction[2], Thresh thresh[2], ParticleForceChange changes[2], SimContext* ctx,
               LogTriggers& triggers) {
  static int continue_logging = 0;
  if (continue_logging > 0) {
    continue_logging -= 1;
    triggers.continuation = true;
    return true;
  }

  if (ctx->proximity_slowdown_enabled) {
    triggers.proximity_slowdown = true;
    return true;
  }

  constexpr double FEMTOMETER = 1e-15;
  constexpr double CLOSE = 5 * FEMTOMETER;

  for (size_t i = 0; i < 2; i++) {
    if (thresh[i].reached_v_threshold && !interaction[i].me->has_logged_v_threshold) {
      triggers.velocity_threshold = true;
      continue_logging = 128;
      return true;
    }
    if (thresh[i].exceeded_planck_threshold && !interaction[i].me->has_logged_planck_threshold) {
      triggers.planck_threshold = true;
      continue_logging = 128;
      return true;
    }
    if (interaction[i].dist < CLOSE) {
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

void formatThresholdWarnings(std::ostringstream& text, ParticleInteraction interaction[2], Thresh thresh[2], SimContext* ctx) {
  for (size_t i = 0; i < 2; i++) {
    if (thresh[i].reached_v_threshold && !interaction[i].me->has_logged_v_threshold) {
      interaction[i].me->has_logged_v_threshold = true;
      ctx->request_interval_log.store(true);
      if (ctx->io_manager) ctx->io_manager->notify();
      std::ostringstream warning;
      warning << "\n🚨 SPEED THRESHOLD: " << interaction[i].me->short_name << " reached " << std::fixed << std::setprecision(2)
              << (thresh[i].v_len / C * 100.0) << "% of speed of light"
              << " (v = " << std::scientific << std::setprecision(3) << thresh[i].v_len << " m/s)\n";
      text << warning.str();
      writePerParticleDetailLog(warning.str(), *interaction[i].me);
    }
    if (thresh[i].exceeded_planck_threshold && !interaction[i].me->has_logged_planck_threshold) {
      interaction[i].me->has_logged_planck_threshold = true;
      ctx->request_interval_log.store(true);
      if (ctx->io_manager) ctx->io_manager->notify();
      std::ostringstream warning;
      warning << "\n⚛️  PLANCK THRESHOLD: " << interaction[i].me->short_name << " exceeded quantum boundary (ℏ = " << std::fixed
              << std::setprecision(1) << thresh[i].planck_energy << "%)\n";
      text << warning.str();
      writePerParticleDetailLog(warning.str(), *interaction[i].me);
    }
  }
}

void formatDetailedPairLog(std::ostringstream& text, ParticleInteraction interaction[2], ParticleForceResult forces[2],
                           ParticleForceChange changes[2], Thresh thresh[2], const LogTriggers& triggers) {
  using std::fixed;
  using std::noshowpos;
  using std::scientific;
  using std::setprecision;
  using std::setw;
  using std::showpos;

  struct TempVars {
    double dist_trav;
    float q_perc;
    double force_pos_dot;
  } t[2];

  for (size_t i = 0; i < 2; i++) {
    t[i].dist_trav = interaction[i].me->dist_traveled_prev_step;
    t[i].q_perc = (interaction[i].me->charge / E_CHARGE) * 100.0f;
    t[i].force_pos_dot = dot(normalize(interaction[i].me->pos), normalize(forces[i].total_f_vec));
  }

  text.imbue(std::locale(""));

  text << interaction[1].me->short_name << "↔" << interaction[0].me->short_name << scientific << setprecision(3)
       << enable_plain_vec_format << " 👣 " << interaction[1].dist;
  for (int i = 1; i >= 0; i--) {
    text << " ∿" << setw(7) << fixed << setprecision(3) << t[i].q_perc << "  🏎️"
         << (thresh[i].reached_v_threshold ? "🚀" : "  ") << setw(6) << (thresh[i].v_len / C) << "  ℏ "
         << (thresh[i].exceeded_planck_threshold ? "⚛️" : "  ") << fixed << setw(6) << setprecision(0)
         << thresh[i].planck_energy;
  }

  for (int i = 1; i >= 0; i--) {
    text << "  " << interaction[i].me->short_name << scientific << setprecision(3) << " 💪" << forces[i].total_f_len << "  Δ∠"
         << (std::fabs(changes[i].angle_change_deg) > DIRECTION_CHANGE_THRESHOLD_DEG ? "🔄" : "  ") << fixed << setw(5)
         << changes[i].angle_change_deg << " °  ∠ " << fixed << showpos << t[i].force_pos_dot << noshowpos;
  }
  text << scientific << "  🧲" << magnitude(interaction[1].dip_dip_f_vec) << "  ⚡ " << magnitude(interaction[1].e_force_vec) << "  Dimo "
       << magnitude(interaction[1].dipole_moving_charge_force) << " " << magnitude(interaction[0].dipole_moving_charge_force) << "  🏃"
       << magnitude(forces[1].lorentz_f) << " " << magnitude(forces[0].lorentz_f);

  text << "  " << triggers.formatPrefix();
}

std::string formatPerParticleLog(SimContext* ctx, ParticleInteraction interaction, ParticleForceResult force,
                                 ParticleForceChange change, Thresh thresh, const LogTriggers& triggers) {
  using std::fixed;
  using std::noshowpos;
  using std::scientific;
  using std::setprecision;
  using std::setw;
  using std::showpos;

  double force_pos_dot = dot(normalize(interaction.me->pos), normalize(force.total_f_vec));
  Vec3 r_me_to_ot = normalize(interaction.ot->pos - interaction.me->pos);

  std::ostringstream text;
  text.imbue(std::locale(""));

  text << interaction.me->short_name << "↔" << interaction.ot->short_name << scientific << setprecision(3) << enable_plain_vec_format
       << " 👣 " << interaction.dist << " ∿" << setw(7) << fixed << ((interaction.me->charge / E_CHARGE) * 100.0f) << "  🏎️"
       << (thresh.reached_v_threshold ? "🚀" : "  ") << setw(6) << setprecision(1) << (thresh.v_len / C) << scientific
       << " ⮕" << interaction.me->vel << "  ℏ " << (thresh.exceeded_planck_threshold ? "⚛️" : "  ") << fixed << setw(6)
       << setprecision(0) << thresh.planck_energy << scientific << setprecision(3) << enable_plain_vec_format << "  r "
       << magnitude(interaction.me->pos) << " ⮕" << interaction.me->pos << setprecision(3) << "  💪" << force.total_f_len << " ⮕ "
       << force.total_f_vec << "  Δ% " << (std::fabs(change.force_change) > FORCE_CHANGE_THRESHOLD ? "📊" : "  ") << fixed
       << setw(6) << setprecision(2) << change.force_change << "  Δ∠"
       << (std::fabs(change.angle_change_deg) > DIRECTION_CHANGE_THRESHOLD_DEG ? "🔄" : "  ") << fixed << setw(5)
       << change.angle_change_deg << " °"
       << "  ∠ " << fixed << showpos << force_pos_dot << noshowpos << scientific << setprecision(3) << "  🧲"
       << magnitude(interaction.dip_dip_f_vec) << scientific << setprecision(2) << "  ⚡ " << magnitude(interaction.e_force_vec)
       << "  Dimo " << magnitude(interaction.dipole_moving_charge_force) << " ⮕" << interaction.dipole_moving_charge_force << "  🏃"
       << magnitude(force.lorentz_f) << setprecision(1) << "  μ⮕" << (interaction.me->magnet_dir * interaction.me->magnet_strength)
       << "  r̂⮕" << r_me_to_ot << "  dt " << ctx->time_step_duration << "  " << std::setw(11) << ctx->n_time_steps;

  text << "  " << triggers.formatPrefix();

  return text.str();
}

static bool did_we_log_this_step = false;

void maybeLogPairDetailsWhenClose(SimContext* ctx, ParticleInteraction interaction[2], ParticleForceResult forces[2]) {
  using std::scientific;
  using std::setprecision;
  using std::setw;

  calcTotalForces(interaction, forces);

  ParticleForceChange changes[2];
  if (ctx->n_time_steps != 0) {
    calcForceChanges(interaction, forces, changes);
  }

  bool thres_reach_1st_time = false;
  Thresh thresh[2];
  for (size_t i = 0; i < 2; i++) {
    thresh[i].v_len = magnitude(interaction[i].me->vel);
    thresh[i].planck_energy = calcAngularMomentumInPlanckUnits(interaction[i].me->momentum, interaction[i].me->pos);
    constexpr double SPEED_THRESHOLD = 0.95 * C;
    constexpr float PLANCK_THRESHOLD = 50.0f;
    thresh[i].reached_v_threshold = thresh[i].v_len >= SPEED_THRESHOLD;
    thresh[i].exceeded_planck_threshold = thresh[i].planck_energy > PLANCK_THRESHOLD;
    thres_reach_1st_time = thres_reach_1st_time || (thresh[i].reached_v_threshold && !interaction[i].me->has_logged_v_threshold);
    thres_reach_1st_time =
        thres_reach_1st_time || (thresh[i].exceeded_planck_threshold && !interaction[i].me->has_logged_planck_threshold);
  }

  LogTriggers triggers;
  constexpr int fast_interval_logging_rate = 500;

  if (shouldLog(interaction, thresh, changes, ctx, triggers)) {
    did_we_log_this_step = true;
    ctx->screenshot_interval_ms.store(
        fast_interval_logging_rate);  // Increase interval logging when we do detail logging.

    std::ostringstream text;
    formatThresholdWarnings(text, interaction, thresh, ctx);
    formatDetailedPairLog(text, interaction, forces, changes, thresh, triggers);

    EscapeVelocityStats esc = calcEscapeVelocityStats(*interaction[0].me, *interaction[1].me, interaction[0].dist, forces[0].total_f_len);
    std::ostringstream esc_text;
    esc_text << scientific << setprecision(2) << "  KE " << esc.KE_rel << "  PE " << esc.PE_eff << "  KE/PE "
             << std::fixed << setprecision(1) << esc.energy_ratio << (esc.can_escape ? " ✓" : " ✗") << "   dt "
             << scientific << ctx->time_step_duration << "  " << setw(11) << ctx->n_time_steps << "\n";
    text << esc_text.str();

    writePhysicsDetailedLog(text.str(), *ctx);

    if (thres_reach_1st_time) {
      std::cout << text.str() << "\n";
    }

    for (size_t i = 0; i < 2; i++) {
      std::string p_info = formatPerParticleLog(ctx, interaction[i], forces[i], changes[i], thresh[i], triggers);
      p_info += esc_text.str();
      writePerParticleDetailLog(p_info, *interaction[i].me);
    }
  } else if (!did_we_log_this_step && ctx->screenshot_interval_ms <= fast_interval_logging_rate) {
    ctx->screenshot_interval_ms.store(1000);
  }
}

}  // namespace

ParticleInteraction* updateInteraction(size_t i, size_t j, Particle& p1, Particle& p2, double dist_len_safe,
                                       const Vec3& e_force_vec) {
  ParticleInteraction* interaction = interaction_cache[i][j];

  if (!interaction_cache_initialized[i][j]) {
    interaction[0].me = &p1;
    interaction[0].ot = &p2;
    interaction[1].me = &p2;
    interaction[1].ot = &p1;
    interaction[0].idx1 = i;
    interaction[0].idx2 = j;
    interaction[1].idx1 = j;
    interaction[1].idx2 = i;
    interaction_cache_initialized[i][j] = true;
  }

  interaction[0].dist = dist_len_safe;
  interaction[1].dist = dist_len_safe;
  interaction[0].e_force_vec = e_force_vec * -1;
  interaction[1].e_force_vec = e_force_vec;

  return interaction;
}

void maybeLogPairDetails(SimContext* ctx, ParticleInteraction interaction[2]) {
  if (ctx->particles.size() > MAX_CACHED_PARTICLES) return;

  ParticleForceResult forces[2];
  constexpr double INTERESTING_CLOSE_DISTANCE = 2e-14;

  if (interaction[0].dist < INTERESTING_CLOSE_DISTANCE || magnitude(interaction[0].dip_dip_f_vec) > 1.0) {
    maybeLogPairDetailsWhenClose(ctx, interaction, forces);
  } else {
    calcTotalForces(interaction, forces);
  }

  for (size_t i = 0; i < 2; i++) {
    size_t idx1 = interaction[i].idx1;
    size_t idx2 = interaction[i].idx2;
    prev_total_force[idx1][idx2] = forces[i].total_f_len;
    prev_force_direction[idx1][idx2] = normalize(forces[i].total_f_vec);
  }
}

void resetDetailedLogState() { did_we_log_this_step = false; }

static void writePhysicsDetailedLog(const std::string& text, SimContext& ctx) {
  ctx.num_detailed_file_logs += 1;  // Exit after 10K invocations to avoid filling up disk, in Hud.cpp
  auto& stream = physicsDetailedLogStream();
  if (!stream.is_open()) return;
  stream << text;
  stream.flush();
  if (ctx.num_detailed_file_logs > 400 * 1000) {
    std::cout << "\n" << text;
    std::cout << "\n400K lines written to detailed log.  Requesting error screenshot and stopping.\n\n" << std::flush;
    ctx.should_save_error_screenshot = true;
    ctx.run_physics_calc_thread = false;
    return;
  }
}

static void writePerParticleLog(const std::string& line, const Particle& particle) {
  std::ofstream& stream = perParticleLogStream(particle);
  if (!stream.is_open()) {
    return;
  }
  stream << line;
  stream.flush();
}

static void writePerParticleDetailLog(const std::string& line, const Particle& particle) {
  std::ofstream& stream = perParticleDetailLogStream(particle);
  if (!stream.is_open()) {
    return;
  }
  stream << line;
  stream.flush();
}

void logEnergyClamp(SimContext& ctx, const Particle& pa, double total_energy_before_clamp, double kinetic_energy,
                    double potential_energy, const Vec3& old_vel) {
  std::ostringstream oss;
  oss << "\nclamp " << (pa.type == ELECTRON ? "E" : "P") << pa.index << std::scientific << std::setprecision(2)
      << " totalE " << total_energy_before_clamp << " KE " << kinetic_energy << " PE " << potential_energy << " limit "
      << CLAMP_TOTAL_ENERGY << " dot(r,v_old) " << dot(pa.pos, old_vel) << " v old " << std::setprecision(2)
      << magnitude(old_vel)                                      // << " →" << old_vel
      << " v new " << std::setprecision(2) << magnitude(pa.vel)  // << " →" << pa.vel
      << enable_plain_vec_format << " r " << magnitude(pa.pos) << " pos" << pa.pos << std::fixed << " steps "
      << ctx.n_time_steps << "\nRequesting error screenshot and exiting because of clamping."
      << "\n";
  writePhysicsDetailedLog(oss.str(), ctx);
  cout << oss.str();
  ctx.should_save_error_screenshot = true;
  ctx.run_physics_calc_thread = false;
}

// Invoked from RenderLoop.cpp every x seconds.  Logs particle state and summary.
void intervalLogging(SimContext& ctx, int current_log_interval_ms) {
  static int n_logs = 0;           // Used as an identifier to match logs from different destinations.
  ctx.num_intermittent_logs += 1;  // Destinations: console, general particle log, particle specific log, HUD display.
  double curr_highest_energy = 0.0;
  size_t curr_highest_energy_idx = 0;
  static size_t prev_highest_energy_idx = 0;

  double total_energy = 0.0;
  double total_ke = 0.0;
  double total_pe = 0.0;

  bool show_vec_details = ctx.log_vector_details_to_console.load();

  // Check if we should only log the closest pair
  // When in slow mode (timestep reduced due to proximity), only log the closest pair
  // However, do a full log at least every DEFAULT_LOG_INTERVAL_MS to maintain context
  static auto last_full_log_time = std::chrono::steady_clock::now();
  auto now = std::chrono::steady_clock::now();
  auto ms_since_full_log = std::chrono::duration_cast<std::chrono::milliseconds>(now - last_full_log_time).count();

  bool log_only_closest_pair = false;
  size_t closest_idx1 = 0;
  size_t closest_idx2 = 0;

  if (ctx.dynamic_logging_enabled && ctx.is_proximity_slowed.load() && ms_since_full_log < DEFAULT_LOG_INTERVAL_MS) {
    log_only_closest_pair = true;
    closest_idx1 = ctx.closest_particle_idx1.load();
    closest_idx2 = ctx.closest_particle_idx2.load();
  } else {
    // Either not in slow mode, or it's been 10+ seconds since last full log
    last_full_log_time = now;
  }

  // Log each particle's state
  for (size_t i = 0; i < ctx.particles.size(); ++i) {
    // Skip this particle if we're only logging the closest pair and this particle isn't one of them
    if (log_only_closest_pair && i != closest_idx1 && i != closest_idx2) {
      continue;
    }

    auto& pa = ctx.particles[i];

    logParticleHeader(pa, i);         // Log particle header (type, index, charge)
    logForces(pa, show_vec_details);  // Log forces (total, angles, Coulomb, magnetic)

    logPosAndRadius(pa);  // Log kinematics (position, velocity)

    // Log energy details (KE, PE, total E) - continues even if NaN detected
    logEnergy(pa, i, ctx, total_ke, total_pe, total_energy, curr_highest_energy, curr_highest_energy_idx);

    // Log proximity and metadata (nearest neighbor, highlight, angle)
    logParticleProximity(pa, i, ctx, prev_highest_energy_idx, ctx.num_intermittent_logs);

    // Write logs
    std::string cons_line_str = cons_line_g.str();
    std::string file_line_str = file_line_g.str();
    std::cout << cons_line_str << std::flush;
    writePerParticleLog(cons_line_str + " " + std::to_string(ctx.n_time_steps), pa);
    writeAllParticleLog(file_line_str);

    // Reset per-logging-interval variables
    pa.precision_loss_since_last_log = false;  // Clear sticky precision loss flag (only cleared here)
    pa.dist_traveled_since_last_log = 0.0;

    // Reset line text buffer.
    cons_line_g.clear();
    cons_line_g.str("");
    file_line_g.clear();
    file_line_g.str("");
  }

  prev_highest_energy_idx = curr_highest_energy_idx;

  if (!log_only_closest_pair) {
    logSummary(ctx, current_log_interval_ms, total_ke, total_pe, total_energy, n_logs);
  }
}
