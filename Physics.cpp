#include "Physics.h"
#include "Constants.h"
#include "Vector.h"

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <csignal>
#include <cmath>
#include <ctime>
#include <fstream>
#include <iomanip>
#include <limits>
#include <filesystem>
#include <system_error>
#include <sstream>
#include <string>
#include <vector>

#if defined(_MSC_VER)
#include <intrin.h>
#endif

constexpr double PLANCK = 1.054571817e-34; // Joules per second
// Inside of this radius we don't consider mgh.  Inside of this radius, potential energy is zero.
// To do: Make this variable based on number of particles.
constexpr double R0_POTENTIAL_WELL = 9e-14; // Like mgh , height is based on the radius of the planet.
constexpr double CLAMP_TOTAL_ENERGY = 1e-9; // Trial and error

// Helper to format a double with single-digit exponent when possible
static std::string format_exp(double val)
{
    std::ostringstream oss;
    oss << std::scientific << std::setprecision(1) << val;
    std::string str = oss.str();
    size_t e_pos = str.find('e');
    if (e_pos != std::string::npos && e_pos + 2 < str.length())
    {
        if (str[e_pos + 2] == '0')
        {
            str.erase(e_pos + 2, 1);
        }
    }
    return str;
}

/**
 * Calculate relativistic kinetic energy from momentum
 * KE = √(p²c² + m²c⁴) - mc²
 *
 * This is equivalent to KE = (γ - 1)mc² where γ = 1/√(1 - v²/c²), but uses momentum
 * directly, which is more efficient when momentum is already available.
 *
 * For relative motion calculations (escape velocity), use the velocity-based formula
 * KE = (γ - 1)μc² with reduced mass μ, calculated from relative velocity.
 */
static inline double calcRelativisticKineticEnergy(const Vec3 &momentum, double mass)
{
    double p_len_sq = magnitude_sq(momentum);
    double rest_energy = mass * C * C;
    double total_rel_energy = std::sqrt(p_len_sq * C * C + rest_energy * rest_energy);
    return total_rel_energy - rest_energy;
}

/**
 * Calculate angular momentum in units of ℏ (reduced Planck constant)
 * Returns (L / ℏ) * 100% where L = |pa| × |r| (relativistic momentum × position)
 */
static inline float calcAngularMomentumInPlanckUnits(const Vec3 &momentum, const Vec3 &position)
{
    double L = magnitude(momentum) * magnitude(position);
    return static_cast<float>((L / PLANCK) * 100.0);
}

/**
 * Escape velocity statistics for a particle pair
 */
struct EscapeVelocityStats
{
    double v_relative;        // Relative velocity magnitude (m/s)
    double KE_rel;       // Relativistic kinetic energy of relative motion (J)
    double PE_eff;       // Effective potential energy F·r (J)
    double energy_ratio; // KE/PE ratio
    bool moving_apart;   // True if particles are moving away from each other
    bool can_escape;     // True if KE >= PE AND moving apart
};

/**
 * Calculate escape velocity statistics for a particle pair
 *
 * @param p1 First particle
 * @param p2 Second particle
 * @param distance Distance between particles (m)
 * @param force_mag Total force magnitude on p1 (N)
 * @return EscapeVelocityStats structure with all escape velocity data
 */
static inline EscapeVelocityStats calcEscapeVelocityStats(const Particle &p1, const Particle &p2,
                                                          double distance, double force_mag)
{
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

    // Calculate relative velocity
    Vec3 rel_vel = p1.vel - p2.vel;
    stats.v_relative = magnitude(rel_vel);

    // Calculate reduced mass: μ = (m1 * m2) / (m1 + m2)
    double reduced_mass = (p1.mass * p2.mass) / (p1.mass + p2.mass);

    // Calculate relativistic kinetic energy of relative motion: KE = (γ - 1)μc²
    double v_rel_sq = stats.v_relative * stats.v_relative;
    double beta_sq = v_rel_sq / (C * C);
    double gamma = 1.0 / std::sqrt(1.0 - beta_sq);
    stats.KE_rel = (gamma - 1.0) * reduced_mass * C * C;

    // Calculate effective potential energy: PE = F·r
    stats.PE_eff = force_mag * distance;

    // Check if particles are moving apart
    Vec3 rel_pos = p2.pos - p1.pos; // Vector from p1 to p2
    stats.moving_apart = dot(rel_vel, rel_pos) > 0.0;

    // Can escape if KE >= PE AND moving apart
    stats.can_escape = (stats.KE_rel >= stats.PE_eff) && stats.moving_apart;
    stats.energy_ratio = stats.KE_rel / stats.PE_eff;

    return stats;
}

namespace
{
    constexpr const char *PHYSICS_LOG_DIR = "logs";

    void ensureLogDirectoryExists()
    {
        static bool initialized = false;
        if (initialized)
            return;
        std::error_code ec;
        std::filesystem::create_directories(PHYSICS_LOG_DIR, ec);
        initialized = true;
    }

    // Generate a single timestamp for all log files in this simulation run
    const std::string &getLogTimestamp()
    {
        static const std::string timestamp = []()
        {
            auto now = std::chrono::system_clock::now();
            std::time_t time_now = std::chrono::system_clock::to_time_t(now);
            std::tm tm_buf;
#if defined(_WIN32)
            localtime_s(&tm_buf, &time_now);
            std::tm *tm_ptr = &tm_buf;
#else
            localtime_r(&time_now, &tm_buf);
            std::tm *tm_ptr = &tm_buf;
#endif
            std::ostringstream oss;
            oss << std::put_time(tm_ptr, "%Y%m%d-%H%M%S");
            return oss.str();
        }();
        return timestamp;
    }

    std::string makePhysicsLogFilename()
    {
        ensureLogDirectoryExists();
        std::ostringstream oss;
        oss << getLogTimestamp() << ".log";
        std::filesystem::path log_path = std::filesystem::path(PHYSICS_LOG_DIR) / oss.str();
        return log_path.string();
    }

    std::ofstream &intervalLogStream()
    {
        static const std::string log_filename = []()
        {
            std::string base_filename = makePhysicsLogFilename();
            std::filesystem::path base_path = base_filename;
            std::filesystem::path interval_path = base_path.parent_path() / ("interval-" + base_path.filename().string());
            return interval_path.string();
        }();
        static std::ofstream log_file(log_filename, std::ios::out | std::ios::trunc);
        return log_file;
    }

    std::ofstream &physicsDetailedLogStream()
    {
        static const std::string detailed_filename = []()
        {
            std::string base_filename = makePhysicsLogFilename();
            std::filesystem::path base_path = base_filename;
            std::filesystem::path detailed_path = base_path.parent_path() / ("detailed-" + base_path.stem().string() + base_path.extension().string());
            return detailed_path.string();
        }();
        static std::ofstream detailed_log(detailed_filename, std::ios::out | std::ios::trunc);
        return detailed_log;
    }

    void writeAllParticleLog(const std::string &text)
    {
        auto &stream = intervalLogStream();
        if (!stream.is_open())
            return;
        stream << text;
        stream.flush();
    }

    void triggerDebuggerBreak()
    {
#if defined(_MSC_VER)
        __debugbreak();
#elif defined(SIGTRAP)
        std::raise(SIGTRAP);
#else
        std::raise(SIGABRT);
#endif
    }

    void writePhysicsDetailedLog(const std::string &text, SimulationContext &ctx)
    {
        ctx.num_detailed_file_logs += 1; // Exit after 10K invocations to avoid filling up disk, in Hud.cpp
        auto &stream = physicsDetailedLogStream();
        if (!stream.is_open())
            return;
        stream << text;
        stream.flush();
        if (ctx.num_detailed_file_logs > 200 * 1000)
        {
            std::cout << "\n"
                      << text;
            std::cout << "\n200K lines written to detailed log.  Requesting error screenshot and stopping.\n\n"
                      << std::flush;
            ctx.should_save_error_screenshot = true;
            ctx.run_physics_calc_thread = false;
            return;
        }
    }

    const std::filesystem::path &particleLogBaseDir()
    {
        static const std::filesystem::path dir = []()
        {
            ensureLogDirectoryExists();
            std::filesystem::path particle_dir = std::filesystem::path(PHYSICS_LOG_DIR) / "particles";
            std::error_code ec;
            std::filesystem::create_directories(particle_dir, ec);
            return particle_dir;
        }();
        return dir;
    }

    std::ofstream &perParticleLogStream(const Particle &particle)
    {
        static std::vector<std::ofstream> streams;
        static std::vector<bool> stream_initialized;

        const std::size_t idx = particle.index;
        if (idx >= streams.size())
        {
            streams.resize(idx + 1);
            stream_initialized.resize(idx + 1, false);
        }

        if (!stream_initialized[idx])
        {
            std::filesystem::path file_path = particleLogBaseDir();
            file_path /= (std::string(particle.type == ELECTRON ? "e" : "p") +
                          std::to_string(particle.index) + "-" + getLogTimestamp() + ".log");
            streams[idx].open(file_path, std::ios::out | std::ios::trunc);
            stream_initialized[idx] = true;
        }

        return streams[idx];
    }

    void writePerParticleLog(const std::string &line, const Particle &particle)
    {
        std::ofstream &stream = perParticleLogStream(particle);
        if (!stream.is_open())
        {
            return;
        }
        stream << line;
        stream.flush();
    }

    std::ofstream &perParticleDetailLogStream(const Particle &particle)
    {
        static std::vector<std::ofstream> detail_streams;
        static std::vector<bool> detail_stream_initialized;

        const std::size_t idx = particle.index;
        if (idx >= detail_streams.size())
        {
            detail_streams.resize(idx + 1);
            detail_stream_initialized.resize(idx + 1, false);
        }

        if (!detail_stream_initialized[idx])
        {
            std::filesystem::path file_path = particleLogBaseDir();
            file_path /= (std::string(particle.type == ELECTRON ? "e" : "p") +
                          std::to_string(particle.index) + "-detail-" + getLogTimestamp() + ".log");
            detail_streams[idx].open(file_path, std::ios::out | std::ios::trunc);
            detail_stream_initialized[idx] = true;
        }

        return detail_streams[idx];
    }

    void writePerParticleDetailLog(const std::string &line, const Particle &particle)
    {
        std::ofstream &stream = perParticleDetailLogStream(particle);
        if (!stream.is_open())
        {
            return;
        }
        stream << line;
        stream.flush();
    }

    void logEnergyClamp(SimulationContext &ctx,
                        const Particle &pa,
                        double total_energy_before_clamp,
                        double kinetic_energy,
                        double potential_energy,
                        const Vec3 &old_vel)
    {
        std::ostringstream oss;
        oss << "\nclamp "
            << (pa.type == ELECTRON ? "E" : "P") << pa.index
            << std::scientific << std::setprecision(2)
            << " totalE " << total_energy_before_clamp
            << " KE " << kinetic_energy
            << " PE " << potential_energy
            << " limit " << CLAMP_TOTAL_ENERGY
            << " dot(r,v_old) " << dot(pa.pos, old_vel)
            << " v old " << std::setprecision(2) << magnitude(old_vel) // << " →" << old_vel
            << " v new " << std::setprecision(2) << magnitude(pa.vel)  // << " →" << pa.vel
            << enable_plain_vec_format
            << " r " << magnitude(pa.pos)
            << " pos" << pa.pos
            << std::fixed
            << " steps " << ctx.n_time_steps
            << "\nRequesting error screenshot and exiting because of clamping."
            << "\n";
        writePhysicsDetailedLog(oss.str(), ctx);
        cout << oss.str();
        ctx.should_save_error_screenshot = true;
        ctx.run_physics_calc_thread = false;
    }

    // ============================================================================
    // Logging Helper Functions (refactored from logParticleState)
    // ============================================================================

    static std::ostringstream cons_line_g;
    static std::ostringstream file_line_g; // _g = global

    void appendLines(std::string append_text)
    {
        cons_line_g << append_text;
        file_line_g << append_text;
    }

    void logParticleHeader(const Particle &pa, size_t idx)
    {
        // Add newline every 4 particles for readability
        if (idx % 4 == 0 && idx != 0)
        {
            file_line_g << "\n";
            std::cout << "\n";
        }

        float charge_percent = (pa.charge / E_CHARGE) * 100.0f;
        std::ostringstream header;
        header << pa.short_name << std::fixed << std::setw(4) << std::setprecision(0)
               << charge_percent << "%";

        appendLines(header.str());
    }

    void logDistanceTraveled(const Particle &pa)
    {
        std::ostringstream dist_stream;
        dist_stream << std::scientific << std::setprecision(1)
                    << "  👣 " << format_exp(pa.dist_traveled_since_last_log)
                    << "  👣 " << format_exp(pa.dist_traveled_prev_step);

        appendLines(dist_stream.str());
    }

    void logForces(const Particle &pa, bool show_vec_details)
    {
        auto append_force_entry = [&](const std::string &label, const Vec3 &vec) -> double
        {
            double vec_len = magnitude(vec);
            std::string len_str = format_exp(vec_len);
            file_line_g << " " << label << " " << len_str << " ⮕" << enable_compact_vec_format << vec;
            cons_line_g << " " << label << " " << len_str;
            if (show_vec_details)
            {
                cons_line_g << " ⮕" << enable_compact_vec_format << vec;
            }
            return vec_len;
        };

        // Log total force and its angle
        double total_force_len = append_force_entry("💪", pa.total_force);

        if (total_force_len > 1e-24)
        {
            constexpr double RAD_TO_DEG = 180.0 / PI;
            double xy_plane_len = std::hypot(pa.total_force[0], pa.total_force[1]);
            double azimuth_deg = std::atan2(pa.total_force[1], pa.total_force[0]) * RAD_TO_DEG;
            double elevation_deg = std::atan2(pa.total_force[2], xy_plane_len) * RAD_TO_DEG;

            std::ostringstream angles;
            angles << std::fixed << std::setprecision(0)
                   << " ang " << std::setw(4) << azimuth_deg << "/" << std::setw(4) << elevation_deg
                   << std::scientific << std::setprecision(1);
            file_line_g << angles.str();
            if (show_vec_details)
                cons_line_g << angles.str();
        }
        else
        {
            file_line_g << " ang  ---/ ---";
            if (show_vec_details)
                cons_line_g << " ang  ---/ ---";
        }

        // Log Coulomb force details
        append_force_entry("E", pa.electric_force_log);

        // Log magnetic force details
        append_force_entry("dd", pa.dipole_dipole_force_log);
        append_force_entry("dimo", pa.dipole_with_moving_charge_forces_log);
        append_force_entry("move", pa.lorentz_force_log);

        // Log dimo and move to file only (not console)
        // std::string dimo_mag_str = format_exp(magnitude(pa.dipole_with_moving_charge_forces_log));
        // cons_line_g << " dimo " << dimo_mag_str << " ⮕" << enable_compact_vec_format << pa.dipole_with_moving_charge_forces_log;
        // std::string move_mag_str = format_exp(magnitude(pa.lorentz_force_log));
        // cons_line_g << " move " << move_mag_str << " ⮕" << enable_compact_vec_format << pa.lorentz_force_log;
    }

    void logPosAndRadius(const Particle &pa)
    {
        std::ostringstream pos_vel_stream;
        pos_vel_stream << std::scientific
                       << "  r " << std::setprecision(2) << magnitude(pa.pos)
                       << "  Vel " << std::setprecision(2) << format_exp(magnitude(pa.vel))
                       << (pa.precision_loss_since_last_log ? " ε" : "  ");

        appendLines(pos_vel_stream.str());
    }

    void logEnergy(Particle &pa, size_t idx, const SimulationContext &ctx,
                   double &total_ke, double &total_pe, double &total_energy,
                   double &curr_highest_energy, size_t &curr_highest_energy_idx)
    {
        // Calculate angular momentum in units of ℏ (using relativistic momentum)
        float planck = calcAngularMomentumInPlanckUnits(pa.momentum, pa.pos);

        double pe = 0.0;
        // Relativistic kinetic energy: KE = √(p²c² + m²c⁴) - mc²
        double ke = calcRelativisticKineticEnergy(pa.momentum, pa.mass);
        total_ke += ke;

        double dist_from_center = magnitude(pa.pos);
        if (pa.type == ELECTRON && dist_from_center > R0_POTENTIAL_WELL)
        {
            // Use average charge, otherwise total energy fluctuation makes it difficult to
            // validate theory that total energy rises due to digital simulation error.
            pe = (K_COULOMB * E_CHARGE * ctx.sum_of_proton_charges) *
                 (1 / R0_POTENTIAL_WELL - 1 / dist_from_center);
            total_pe += pe;
        }

        double energy = pe + ke;
        total_energy += energy;

        if (energy > curr_highest_energy && pa.type == ELECTRON)
        {
            curr_highest_energy = energy;
            curr_highest_energy_idx = idx;
        }

        std::ostringstream e_os;
        e_os << std::setprecision(2) << std::scientific
             << " ke " << ke
             << " pe " << pe
             << " te " << energy << (pa.clamped ? " >" : "  ")
             << " ℏ " << std::fixed << std::setw(4) << std::setprecision(0) << planck
             << std::scientific << std::setprecision(1);

        file_line_g << e_os.str();
        cons_line_g << e_os.str();
        pa.clamped = false;
    }

    void logParticleProximity(const Particle &pa, size_t idx, const SimulationContext &ctx,
                              size_t prev_highest_energy_idx, int n_logs)
    {
        // Use pre-calculated nearest neighbor data from physics thread
        size_t nearest_idx = pa.nearest_neighbor_idx;
        double min_dist_sq = pa.nearest_neighbor_dist_sq_log; // Use logging version to avoid race condition
        double distance = std::sqrt(min_dist_sq);

        // Energy highlight marker
        std::ostringstream highlight;
        highlight << (idx == prev_highest_energy_idx ? " 🚀 " : "    ");
        appendLines(highlight.str());

        // Nearest neighbor info
        std::ostringstream near_info;
        near_info << " Near " << std::setprecision(2) << std::setw(7)
                  << distance << " to "
                  << ctx.particles[nearest_idx].type_str + std::to_string(nearest_idx);
        appendLines(near_info.str());

        // If particles are closer than ESCAPE_VEL_LOG_THRESHOLD, log escape velocity statistics
        if (distance < ESCAPE_VEL_LOG_THRESHOLD)
        {
            const Particle &neighbor = ctx.particles[nearest_idx];

            // Calculate escape velocity statistics using shared helper function
            double force_mag = magnitude(pa.total_force);
            EscapeVelocityStats esc = calcEscapeVelocityStats(pa, neighbor, distance, force_mag);

            // Log escape statistics
            std::ostringstream esc_vel_info;
            esc_vel_info << "  KE " << std::scientific << std::setprecision(2) << esc.KE_rel
                         << "  PE " << esc.PE_eff
                         << "  v_relative " << esc.v_relative << " (" << std::fixed << std::setprecision(3) << (esc.v_relative / C) << "c)"
                         << "  ratio " << std::setprecision(3) << esc.energy_ratio
                         << (esc.can_escape ? " ✓ESC " : " BOUND");
            appendLines(esc_vel_info.str());
        }

        // Angle between position and velocity
        std::ostringstream angle_value;
        angle_value << " ∠" << std::setprecision(1) << std::setw(8) << dot(pa.pos, pa.vel);
        appendLines(angle_value.str());

        // Log count
        std::ostringstream log_count;
        log_count << " n" << std::setw(4) << n_logs << "\n";
        appendLines(log_count.str());
    }

    // Log simulation summary
    void logSummary(const SimulationContext &ctx, int current_log_interval_ms,
                    double total_ke, double total_pe, double total_energy, int n_logs)
    {
        static int prev_detailed_logs = 0;
        static long prev_logged_step_count = 0;

        const auto now = std::chrono::steady_clock::now();
        double elapsed_seconds = std::chrono::duration<double>(now - ctx.start_time).count();
        long total_steps = ctx.n_time_steps.load();
        long delta_steps = total_steps - prev_logged_step_count;
        prev_logged_step_count = total_steps;

        std::ostringstream summary;
        summary.imbue(std::locale("")); // Enable thousands separator for readability

        summary << "   ke " << std::setprecision(1) << std::scientific << total_ke
                << "  pe " << total_pe << "  total e " << std::setprecision(2) << total_energy;
        summary << "   sim time: " << ctx.simulation_time
                << std::scientific << std::setprecision(2)
                << "  dt " << ctx.time_step_duration.load()
                << "  Elapsed " << std::fixed << std::setprecision(0) << elapsed_seconds << " s"
                << "   n" << std::setw(5) << n_logs
                << "  ▄▆█ " << total_steps << " Δ " << delta_steps
                << "  detailed logs " << (ctx.num_detailed_file_logs - prev_detailed_logs);

        if (current_log_interval_ms != DEFAULT_LOG_INTERVAL_MS)
        {
            summary << " interval " << current_log_interval_ms << " ms";
        }

        prev_detailed_logs = ctx.num_detailed_file_logs;
        summary << "\n";

        std::string summary_text = summary.str();
        writeAllParticleLog(summary_text);
        std::cout << summary_text << std::flush;
    }

} // namespace

// Invoked from RenderLoop.cpp every 10? seconds.
void logParticleState(SimulationContext &ctx, int current_log_interval_ms)
{
    static int n_logs = 0; // Used as an identifier to match logs from different destinations.
    n_logs += 1;           // 3 destinations: console, general particle log, particle specific log.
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

    if (ctx.dynamic_logging_enabled && ctx.is_proximity_slowed.load() && ms_since_full_log < DEFAULT_LOG_INTERVAL_MS)
    {
        log_only_closest_pair = true;
        closest_idx1 = ctx.closest_particle_idx1.load();
        closest_idx2 = ctx.closest_particle_idx2.load();
    }
    else
    {
        // Either not in slow mode, or it's been 10+ seconds since last full log
        last_full_log_time = now;
    }

    // Log each particle's state
    for (size_t i = 0; i < ctx.particles.size(); ++i)
    {
        // Skip this particle if we're only logging the closest pair and this particle isn't one of them
        if (log_only_closest_pair && i != closest_idx1 && i != closest_idx2)
        {
            continue;
        }

        auto &pa = ctx.particles[i];

        logParticleHeader(pa, i);        // Log particle header (type, index, charge)
        logDistanceTraveled(pa);         // Log distance traveled since last log and in previous step
        logForces(pa, show_vec_details); // Log forces (total, angles, Coulomb, magnetic)

        logPosAndRadius(pa); // Log kinematics (position, velocity)

        // Log energy details (KE, PE, total E)
        logEnergy(pa, i, ctx, total_ke, total_pe, total_energy, curr_highest_energy, curr_highest_energy_idx);

        // Log proximity and metadata (nearest neighbor, highlight, angle)
        logParticleProximity(pa, i, ctx, prev_highest_energy_idx, n_logs);

        // Write logs
        std::string cons_line_str = cons_line_g.str();
        std::string file_line_str = file_line_g.str();
        writePerParticleLog(cons_line_str, pa);
        writeAllParticleLog(file_line_str);
        std::cout << cons_line_str << std::flush;

        // Reset per-logging-interval variables
        pa.precision_loss_since_last_log = false; // Clear sticky precision loss flag (only cleared here)
        pa.dist_traveled_since_last_log = 0.0;

        // Reset line text buffer.
        cons_line_g.clear();
        cons_line_g.str("");
        file_line_g.clear();
        file_line_g.str("");
    }

    prev_highest_energy_idx = curr_highest_energy_idx;

    if (!log_only_closest_pair)
    {
        logSummary(ctx, current_log_interval_ms, total_ke, total_pe, total_energy, n_logs);
    }
}

namespace
{
    constexpr double BOHR_RADIUS = 5.29177210903e-11;      // meters
    constexpr double DONT_ESCAPE_RADIUS = BOHR_RADIUS / 4; // A cheat for digital errors of gaining energy.
    constexpr double DONT_ESCAPE_RADIUS_SQ = DONT_ESCAPE_RADIUS * DONT_ESCAPE_RADIUS;

    void enforceEscapeRadius(SimulationContext &ctx)
    {
        for (size_t i = 0; i < ctx.particles.size(); ++i)
        {
            auto &pa = ctx.particles[i];
            if (magnitude_sq(pa.pos) > DONT_ESCAPE_RADIUS_SQ)
            {
                std::cout << "\tPARTICLE " << i << " EXCEEDED DON'T ESCAPE RADIUS. Setting velocity to zero.  Was: " << pa.vel << "\n";
                pa.vel = {0.0, 0.0, 0.0};
                pa.pos = normalize(pa.pos) * DONT_ESCAPE_RADIUS * 0.98;
            }
        }
    }

    static double prev_total_force[8][8];
    static Vec3 prev_force_direction[8][8];

    struct ParticleForceResult
    {
        Vec3 lorentz_f;
        Vec3 total_f_vec;
        double total_f_len;
    };

    struct ForcePairings
    {
        Particle *me;
        Particle *ot;      // Other
        size_t idx1, idx2; // Same as me->index and ot->index.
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
    static ForcePairings force_pairs[8][8][2]; // [particle_i][particle_j][0=i's view, 1=j's view]
    static bool force_pairs_initialized[8][8] = {false};

    struct ParticleForceChange
    {
        double force_change;
        double angle_change_deg;
    }; // Set in calcForceChanges()

    struct Thresh
    {
        double v_len;
        float planck_energy;
        bool reached_v_threshold;
        bool exceeded_planck_threshold;
    };

    void calcTotalForces(ForcePairings fp[2], ParticleForceResult forces[2])
    {
        for (size_t i = 0; i < 2; i++)
        {
            forces[i].lorentz_f = fp[i].me->charge * cross(fp[i].me->vel, fp[i].B_total_from_ot_at_me);
            forces[i].total_f_vec = fp[i].e_force_vec + fp[i].dip_dip_f_vec + fp[i].dipole_moving_charge_force + forces[i].lorentz_f;
            forces[i].total_f_len = magnitude(forces[i].total_f_vec);
        }
    }

    void calcForceChanges(ForcePairings fp[], ParticleForceResult forces[], ParticleForceChange changes[])
    {
        for (size_t i = 0; i < 2; i++)
        {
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

    bool shouldLogPairAnomalies(ForcePairings fp[2], Thresh thresh[2], ParticleForceChange changes[2])
    {
        static int continue_logging = 0;
        if (continue_logging > 0)
        {
            continue_logging -= 1;
            return true;
        }
        if (fp[0].dist < 9e-17) // Lower the distance to decrease logging.
            return true;

        constexpr double FEMTOMETER = 1e-15;
        constexpr double CLOSE = 5 * FEMTOMETER;
        // constexpr double VERY_CLOSE = 1 * FEMTOMETER;
        constexpr double FORCE_CHANGE_THRESHOLD = 2.5;
        constexpr double DIRECTION_CHANGE_THRESHOLD_DEG = 0.5;

        for (size_t i = 0; i < 2; i++)
        {
            if (thresh[i].reached_v_threshold && !fp[i].me->has_logged_v_threshold)
            {
                continue_logging = 8;
                return true;
            }
            if (thresh[i].exceeded_planck_threshold && !fp[i].me->has_logged_planck_threshold)
            {
                continue_logging = 8;
                return true;
            }
            if (fp[i].dist < CLOSE)
            {

                if (std::fabs(changes[i].force_change) > FORCE_CHANGE_THRESHOLD)
                {
                    continue_logging = 8;
                    return true;
                }
                if (std::fabs(changes[i].angle_change_deg) > DIRECTION_CHANGE_THRESHOLD_DEG)
                {
                    continue_logging = 8;
                    return true;
                }
            }
        }

        return false;
    }

    void formatThresholdWarnings(std::ostringstream &text, ForcePairings fp[2], Thresh thresh[2])
    {
        for (size_t i = 0; i < 2; i++)
        {
            if (thresh[i].reached_v_threshold && !fp[i].me->has_logged_v_threshold)
            {
                fp[i].me->has_logged_v_threshold = true;
                std::ostringstream warning;
                warning << "\n🚨 SPEED THRESHOLD: " << fp[i].me->short_name
                        << " reached " << std::fixed << std::setprecision(2)
                        << (thresh[i].v_len / C * 100.0) << "% of speed of light"
                        << " (v = " << std::scientific << std::setprecision(3) << thresh[i].v_len << " m/s)\n";
                text << warning.str();
                writePerParticleDetailLog(warning.str(), *fp[i].me);
            }
            if (thresh[i].exceeded_planck_threshold && !fp[i].me->has_logged_planck_threshold)
            {
                fp[i].me->has_logged_planck_threshold = true;
                std::ostringstream warning;
                warning << "\n⚛️  PLANCK THRESHOLD: " << fp[i].me->short_name
                        << " exceeded quantum boundary (ℏ = " << std::fixed << std::setprecision(1)
                        << thresh[i].planck_energy << "%)\n";
                text << warning.str();
                writePerParticleDetailLog(warning.str(), *fp[i].me);
            }
        }
    }

    void formatDetailedPairLog(std::ostringstream &text, SimulationContext *ctx, ForcePairings fp[2],
                               ParticleForceResult forces[2], ParticleForceChange changes[2], Thresh thresh[2])
    {
        using std::fixed;
        using std::noshowpos;
        using std::scientific;
        using std::showpos;

        struct TempVars
        {
            double dist_trav;
            float q_perc;
            double force_pos_dot;
        } t[2];

        for (size_t i = 0; i < 2; i++)
        {
            t[i].dist_trav = fp[i].me->dist_traveled_prev_step;
            t[i].q_perc = (fp[i].me->charge / E_CHARGE) * 100.0f;
            // Calculate force direction relative to position (radial vs tangential)
            t[i].force_pos_dot = dot(normalize(fp[i].me->pos), normalize(forces[i].total_f_vec));
        }

        text.imbue(std::locale(""));
        text << fp[1].me->short_name << "↔" << fp[0].me->short_name << scientific << setprecision(3) << enable_plain_vec_format
             << " near " << fp[1].dist;
        for (int i = 1; i >= 0; i--)
        {
            text << " ⚡" << setw(7) << fixed << setprecision(3)
                 << t[i].q_perc << "  v " << setw(6) << (thresh[i].v_len / C) << scientific
                 << " 👣 " << setw(8) << t[i].dist_trav << setprecision(0)
                 << "  ℏ " << fixed << setw(6) << thresh[i].planck_energy;
        }
        for (int i = 1; i >= 0; i--)
        {
            text << "  " << fp[i].me->short_name << scientific << setprecision(3)
                 << " 💪 " << forces[i].total_f_len << "  Δ ∠ " << fixed << setw(5)
                 << changes[i].angle_change_deg
                 << " °  ∠ " << fixed << showpos << t[i].force_pos_dot << noshowpos;
        }
        // << "  " << pfi.p2.short_name << " 💪 " << forces[1].total_f_len << scientific << "  Δ ∠ " << fixed << setw(5) << f_changes[1].angle_change_deg << " °  ∠ " << fixed << showpos << p2_force_pos_dot << noshowpos << scientific
        text << scientific
             << "  Dd " << magnitude(fp[1].dip_dip_f_vec)
             << "  E " << magnitude(fp[1].e_force_vec)
             << "  Dmc " << magnitude(fp[1].dipole_moving_charge_force) << " " << magnitude(fp[0].dipole_moving_charge_force)
             << "  Lor " << magnitude(forces[1].lorentz_f) << " " << magnitude(forces[0].lorentz_f);

        // Add escape velocity statistics
        EscapeVelocityStats esc = calcEscapeVelocityStats(*fp[0].me, *fp[1].me, fp[0].dist, forces[0].total_f_len);
        text << scientific << setprecision(2)
             << "  KE/PE " << fixed << setprecision(3) << esc.energy_ratio
             << (esc.can_escape ? " ✓" : " ✗")
             << "   dt " << scientific << ctx->time_step_duration << "  " << setw(11) << ctx->n_time_steps
             << "\n";
    }

    inline std::string formatParticleInfo(SimulationContext *ctx, ForcePairings fp, ParticleForceResult force,
                                          ParticleForceChange change, Thresh thresh)
    {
        using std::fixed;
        using std::noshowpos;
        using std::scientific;
        using std::setprecision;
        using std::setw;
        using std::showpos;

        double force_pos_dot = dot(normalize(fp.me->pos), normalize(force.total_f_vec));
        Vec3 r_me_to_ot = normalize(fp.ot->pos - fp.me->pos);

        std::ostringstream text;
        text.imbue(std::locale("")); // Causes commas in the number of time steps.
        text << fp.me->short_name << "↔" << fp.ot->short_name
             << scientific << setprecision(3) << enable_plain_vec_format
             << " near " << fp.dist
             << " ⚡" << setw(7) << fixed << ((fp.me->charge / E_CHARGE) * 100.0f)
             << "  v " << setw(6) << setprecision(1) << (thresh.v_len / C) << scientific << " ⮕" << fp.me->vel
             << " 👣 " << setw(8) << setprecision(2) << fp.me->dist_traveled_prev_step
             << "  ℏ " << fixed << setw(6) << setprecision(0) << thresh.planck_energy
             << scientific << setprecision(3) << enable_plain_vec_format
             << "  r " << magnitude(fp.me->pos) << " ⮕" << fp.me->pos << setprecision(3)
             << "  💪 " << force.total_f_len << " ⮕ " << force.total_f_vec
             << "  Δ% " << fixed << setw(5) << change.force_change
             << "  Δ ∠ " << fixed << setw(5) << change.angle_change_deg << " °"
             << "  ∠ " << fixed << showpos << force_pos_dot << noshowpos << scientific << setprecision(3)
             << "  Dd " << magnitude(fp.dip_dip_f_vec) << scientific << setprecision(2)
             << "  E " << magnitude(fp.e_force_vec)
             << "  Dmc " << magnitude(fp.dipole_moving_charge_force) << " ⮕" << fp.dipole_moving_charge_force
             << "  Lor " << magnitude(force.lorentz_f) << setprecision(1)
             << "  μ⮕" << (fp.me->magnet_dir * fp.me->magnet_strength)
             << "  v_ot⮕" << fp.ot->vel
             << "  r̂⮕" << r_me_to_ot
             << "  dt " << ctx->time_step_duration << "  " << std::setw(11) << ctx->n_time_steps
             << "\n";
        return text.str();
    }

    static bool did_we_log_this_step = false;

    /*
        Had a problem with huge forces at close distances.
        Code does detail logging in that case.
        Issue minimized when implemented special relativity.
    */
    void maybeLogPairDetailsWhenClose(SimulationContext *ctx,
                                      ForcePairings fp[2], ParticleForceResult forces[2])
    {
        // Calculate total forces on each particle
        calcTotalForces(fp, forces);
        // std::array<ParticleForceResult, 2> forces = calcTotalForces(pfi);

        ParticleForceChange changes[2];
        // Calculate force changes from previous timestep
        if (ctx->n_time_steps != 0)
        {
            calcForceChanges(fp, forces, changes);
        }

        bool thres_reach_1st_time = false;
        Thresh thresh[2];
        for (size_t i = 0; i < 2; i++)
        {
            thresh[i].v_len = magnitude(fp[i].me->vel);
            thresh[i].planck_energy = calcAngularMomentumInPlanckUnits(fp[i].me->momentum, fp[i].me->pos);
            constexpr double SPEED_THRESHOLD = 0.95 * C; // 95% of speed of light (m/s)
            constexpr float PLANCK_THRESHOLD = 100.0;
            thresh[i].reached_v_threshold = thresh[i].v_len >= SPEED_THRESHOLD;
            thresh[i].exceeded_planck_threshold = thresh[i].planck_energy > PLANCK_THRESHOLD;
            thres_reach_1st_time = thres_reach_1st_time || (thresh[i].reached_v_threshold && !fp[i].me->has_logged_v_threshold);
            thres_reach_1st_time = thres_reach_1st_time || (thresh[i].exceeded_planck_threshold && !fp[i].me->has_logged_planck_threshold);
        }

        // Determine if we should log
        bool should_log = shouldLogPairAnomalies(fp, thresh, changes);

        if (should_log)
        {
            did_we_log_this_step = true;
            // Change screenshot interval to 500ms when anomalies are detected
            ctx->screenshot_interval_ms.store(300); // Doesn't work.  Resets below in current step.

            std::ostringstream text;

            // Format threshold warnings and update flags
            formatThresholdWarnings(text, fp, thresh);

            // Format detailed pair log
            formatDetailedPairLog(text, ctx, fp, forces, changes, thresh);

            // Write to detailed log file
            writePhysicsDetailedLog(text.str(), *ctx);

            // Write to console if threshold crossed
            if (thres_reach_1st_time)
            {
                cout << text.str() << "\n";
            }

            // Each particle's specific information
            for (size_t i = 0; i < 2; i++)
            {
                std::string p_info = formatParticleInfo(ctx, fp[i], forces[i], changes[i], thresh[i]);
                writePerParticleDetailLog(p_info, *fp[i].me);
            }
        }
        else
        {
            if (!did_we_log_this_step && ctx->screenshot_interval_ms == 300)
            {
                ctx->screenshot_interval_ms.store(800);
            }
        }
    }

    void maybeLogPairDetails(SimulationContext *ctx, ForcePairings fp[2])
    {
        ParticleForceResult forces[2];

        if (ctx->particles.size() > 8)
            return;

        constexpr double INTERESTING_CLOSE_DISTANCE = 2e-14;

        if (fp[0].dist < INTERESTING_CLOSE_DISTANCE || magnitude(fp[0].dip_dip_f_vec) > 1.0)
        {
            maybeLogPairDetailsWhenClose(ctx, fp, forces); // Sets forces array.
        }
        else
        {
            calcTotalForces(fp, forces); // Sets forces array.
        }

        // Update force history for next comparison
        for (size_t i = 0; i < 2; i++)
        {
            size_t idx1 = fp[i].idx1;
            size_t idx2 = fp[i].idx2;
            prev_total_force[idx1][idx2] = forces[i].total_f_len;
            prev_force_direction[idx1][idx2] = normalize(forces[i].total_f_vec);
        }
    }

    // Get force pairings from static storage, initializing particle pointers on first call
    ForcePairings *initAndGetForcePairings(size_t i, size_t j, Particle &p1, Particle &p2,
                                           double dist_len_safe, Vec3 e_force_vec)
    {
        ForcePairings *fp = force_pairs[i][j];

        // Initialize particle pointers only on first call
        if (!force_pairs_initialized[i][j])
        {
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
    double calcPairForces(Particle &p1, Particle &p2, SimulationContext *ctx, size_t i, size_t j)
    {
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
        if (ctx->particles.size() <= 8)
        {
            // Get static force pairings array (initialized on first call, updated each timestep)
            fp = initAndGetForcePairings(i, j, p1, p2, dist_len_safe, e_force_vec);
        }
        else
        {
            cout << "force pairing array handles up to max 8 particles.";
            triggerDebuggerBreak();
        }

        // Track force sources for visualization
        Vec3 force_on_p1 = e_force_vec * -1.0;
        Vec3 force_on_p2 = e_force_vec;
        // Force on p1 comes FROM p2
        if (p2.type == PROTON)
        {
            p1.e_force_from_protons += force_on_p1;
            p2.e_force_from_protons += force_on_p2;
        }
        else
        {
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

        Vec3 net_dipole_components = dipole_component_1 + dipole_component_2 +
                                     dipole_component_3 + dipole_component_4;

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
        Vec3 B_dipole_from_p1_at_p2 = (K_MAGNETIC / softened_distance_cubed) *
                                      (dipole_field_projection_from_p1 - p1_dipole_moment);

        // B-field at p2's location from p1's moving charge (Biot-Savart)
        Vec3 B_biot_savart_from_p1_at_p2 = (K_MAGNETIC * p1.charge / dist_len_sq_safe) *
                                           cross(p1.vel, unit_dist_vec_from_p1_to_p2);

        // Total B-field at p2 from p1 (both dipole and moving charge contributions)
        fp[1].B_total_from_ot_at_me = B_dipole_from_p1_at_p2 + B_biot_savart_from_p1_at_p2;
        p2.B_field += fp[1].B_total_from_ot_at_me;

        // B-field at p1's location from p2's dipole
        double p2_moment_dot_rhat_at_p1 = dot(p2_dipole_moment, unit_vec_from_p2_to_p1);
        Vec3 dipole_field_projection_from_p2 = 3.0 * p2_moment_dot_rhat_at_p1 * unit_vec_from_p2_to_p1;
        Vec3 B_dipole_from_p2_at_p1 = (K_MAGNETIC / softened_distance_cubed) *
                                      (dipole_field_projection_from_p2 - p2_dipole_moment);

        // B-field at p1's location from p2's moving charge (Biot-Savart)
        Vec3 B_biot_savart_from_p2_at_p1 = (K_MAGNETIC * p2.charge / dist_len_sq_safe) *
                                           cross(p2.vel, unit_vec_from_p2_to_p1);

        // Total B-field at p1 from p2 (both dipole and moving charge contributions)
        fp[0].B_total_from_ot_at_me = B_dipole_from_p2_at_p1 + B_biot_savart_from_p2_at_p1;
        p1.B_field += fp[0].B_total_from_ot_at_me;

        // Track nearest neighbor for each particle (for escape velocity logging)
        if (distance_len_sq < p1.nearest_neighbor_dist_sq)
        {
            p1.nearest_neighbor_dist_sq = distance_len_sq;
            p1.nearest_neighbor_idx = j;
        }
        if (distance_len_sq < p2.nearest_neighbor_dist_sq)
        {
            p2.nearest_neighbor_dist_sq = distance_len_sq;
            p2.nearest_neighbor_idx = i;
        }

        // Log details near singularities
        maybeLogPairDetails(ctx, fp);
        return distance_len_sq;
    }

    void applyEnergyClamping(Particle &pa, SimulationContext &ctx)
    {
        return;
        if (pa.type == ELECTRON)
        {
            // Relativistic energy calculations and clamping
            double ke = calcRelativisticKineticEnergy(pa.momentum, pa.mass);
            double total_energy = ke;
            double pe = 0;
            double r = magnitude(pa.pos);
            if (r > R0_POTENTIAL_WELL)
            {
                pe = (K_COULOMB * E_CHARGE * ctx.sum_of_proton_charges) *
                     (1.0 / R0_POTENTIAL_WELL - 1.0 / r);
                total_energy += pe;

                // Energy clamping to prevent escape
                if (dot(pa.pos, pa.vel) > 0.0)
                {
                    if (total_energy > CLAMP_TOTAL_ENERGY)
                    {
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

    void calcEnergyForParticle(Particle &pa, SimulationContext &ctx, double dt)
    {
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
        if (B_field_mag_sq > MAGNET_DIR_MIN_FIELD_SQ)
        {
            Vec3 desired_dir = normalize(pa.B_field);
            Vec3 blended_dir = pa.magnet_dir * (1.0 - MAGNET_DIR_SMOOTH_ALPHA) +
                               desired_dir * MAGNET_DIR_SMOOTH_ALPHA;
            double blended_mag_sq = magnitude_sq(blended_dir);
            if (blended_mag_sq > MAGNET_DIR_MIN_BLEND_NORM_SQ)
            {
                pa.magnet_dir = normalize(blended_dir);
            }
            else
            {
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
        if (denom_sq > 0.0 && p_len_sq > 0.0)
        {
            // Compute β² = (|pa|c / E)² = p² / (p² + m²c²) and clamp it to [0,1] to handle rounding.
            double beta_sq = p_len_sq / denom_sq;
            if (beta_sq > 1.0)
            {
                beta_sq = 1.0;
            }
            else if (beta_sq < 0.0)
            {
                beta_sq = 0.0;
            }
            // Recover speed = βc guarded against floating-point overshoot of c.
            double speed = std::sqrt(beta_sq) * C;
            if (speed >= C)
            {
                speed = std::nextafter(C, 0.0); // Guard against floating-point overshoot.
            }
            // Momentum direction is safe because we already gate on |pa| > 0.
            double p_len = std::sqrt(p_len_sq);
            Vec3 direction = pa.momentum / p_len;
            pa.vel = direction * speed;
        }
        else
        {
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
        if (v_mag > C)
        {
            std::cerr << "\n⚠️  RELATIVISTIC ERROR: Velocity exceeds speed of light!\n"
                      << "  Particle: " << pa.short_name << " (" << (pa.type == ELECTRON ? "electron" : "proton") << ")\n"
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
        if (pa.precision_loss_prev_step)
        {
            pa.precision_loss_since_last_log = true; // Sticky flag - only cleared by interval logger
        }

        applyEnergyClamping(pa, ctx);
    }

} // namespace

void physics_calc_thread(SimulationContext *ctx)
{
    ctx->simulation_time = 0.0;
    while (ctx->run_physics_calc_thread)
    {
        double current_phase = 0.0;
        double dt = ctx->time_step_duration.load();
        double sim_time = ctx->simulation_time;

        for (auto &pa : ctx->particles)
        {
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

        double min_dist_sq_this_step = std::numeric_limits<double>::max();
        size_t closest_idx1 = 0;
        size_t closest_idx2 = 0;
        did_we_log_this_step = false;

        for (size_t i = 0; i < ctx->particles.size(); ++i)
        {
            for (size_t j = i + 1; j < ctx->particles.size(); ++j)
            {
                auto &p2 = ctx->particles[j];
                auto &p1 = ctx->particles[i];
                double distance_len_sq = calcPairForces(p1, p2, ctx, i, j);
                if (distance_len_sq < min_dist_sq_this_step)
                {
                    min_dist_sq_this_step = distance_len_sq;
                    closest_idx1 = i;
                    closest_idx2 = j;
                }
            }
        }

        // Used when we want extra logging if particles are close
        ctx->min_particle_dist_sq = min_dist_sq_this_step;
        ctx->closest_particle_idx1 = closest_idx1;
        ctx->closest_particle_idx2 = closest_idx2;

        // Dynamically adjust timestep based on particle proximity
        // Slow down when particles are very close for better accuracy
        double baseline_dt = ctx->baseline_time_step.load();
        double new_dt;
        bool is_proximity_slowed = false;

        if (ctx->proximity_slowdown_enabled.load())
        {
            constexpr double PROXIMITY_SLOWDOWN_FACTOR = 0.001; // Slow down of DEFAULT_TIME_STEP when very close
            double slow_dt = DEFAULT_TIME_STEP * PROXIMITY_SLOWDOWN_FACTOR;

            // Skip proximity slowdown if user's baseline is already slower than our target
            if (baseline_dt <= slow_dt)
            {
                // User has manually set a very slow timestep - respect it
                new_dt = baseline_dt;
                is_proximity_slowed = false;
            }
            else if (min_dist_sq_this_step <= EXTRA_LOGGING_PROXIMITY_THRESHOLD_SQ)
            {
                // Very close - use slow timestep (1% of DEFAULT_TIME_STEP)
                new_dt = slow_dt;
                is_proximity_slowed = true;
            }
            else if (min_dist_sq_this_step >= NO_EXTRA_LOGGING_SAFE_DISTANCE_SQ)
            {
                // Far apart - revert to user's baseline timestep
                new_dt = baseline_dt;
            }
            else
            {
                // Interpolate logarithmically between slow and baseline timestep
                double log_min_dist = std::log(EXTRA_LOGGING_PROXIMITY_THRESHOLD_SQ);
                double log_max_dist = std::log(NO_EXTRA_LOGGING_SAFE_DISTANCE_SQ);
                double clamped_dist_sq = std::max(min_dist_sq_this_step, EXTRA_LOGGING_PROXIMITY_THRESHOLD_SQ);
                double log_curr_dist = std::log(clamped_dist_sq);
                double alpha = (log_curr_dist - log_min_dist) / (log_max_dist - log_min_dist);
                double log_slow_dt = std::log(slow_dt);
                double log_baseline_dt = std::log(baseline_dt);
                double log_new_dt = log_slow_dt + alpha * (log_baseline_dt - log_slow_dt);
                new_dt = std::exp(log_new_dt);
                is_proximity_slowed = true; // Also considered slowed during interpolation
            }
        }
        else
        {
            // Proximity slowdown disabled - always use baseline timestep
            new_dt = baseline_dt;
            is_proximity_slowed = false;
        }
        ctx->time_step_duration.store(new_dt);
        ctx->is_proximity_slowed.store(is_proximity_slowed);

        // Log proximity slowdown/speedup transitions (throttled to max once per 5 seconds)
        static bool prev_proximity_slowed = false;
        static auto last_proximity_log_time = std::chrono::steady_clock::now() - std::chrono::seconds(10);
        auto now = std::chrono::steady_clock::now();

        if (is_proximity_slowed && !prev_proximity_slowed)
        {
            // Transition to slowed state
            if (std::chrono::duration_cast<std::chrono::seconds>(now - last_proximity_log_time).count() >= 5)
            {
                double min_dist = std::sqrt(min_dist_sq_this_step);
                std::cout << "⚠ PROXIMITY SLOWDOWN: "
                          << ctx->particles[closest_idx1].short_name << "↔" << ctx->particles[closest_idx2].short_name
                          << " particles within "
                          << std::scientific << std::setprecision(2) << min_dist << " m ("
                          << std::fixed << std::setprecision(1) << (min_dist * 1e15) << " fm)"
                          << " → dt reduced to " << std::scientific << new_dt << " s\n"
                          << std::flush;
                last_proximity_log_time = now;
            }
        }
        else if (!is_proximity_slowed && prev_proximity_slowed)
        {
            // Transition to normal speed
            if (std::chrono::duration_cast<std::chrono::seconds>(now - last_proximity_log_time).count() >= 5)
            {
                double min_dist = std::sqrt(min_dist_sq_this_step);
                std::cout << "✓ PROXIMITY SPEEDUP: "
                          << ctx->particles[closest_idx1].short_name << "↔" << ctx->particles[closest_idx2].short_name
                          << " particles separated to "
                          << std::scientific << std::setprecision(2) << min_dist << " m ("
                          << std::fixed << std::setprecision(1) << (min_dist * 1e15) << " fm)"
                          << " → dt restored to " << std::scientific << new_dt << " s\n"
                          << std::flush;
                last_proximity_log_time = now;
            }
        }
        prev_proximity_slowed = is_proximity_slowed;

        for (size_t particle_idx = 0; particle_idx < ctx->particles.size(); ++particle_idx)
        {
            auto &pa = ctx->particles[particle_idx];
            calcEnergyForParticle(pa, *ctx, dt);
        }

        enforceEscapeRadius(*ctx);

        sim_time += dt;
        ctx->simulation_time = sim_time;
        ctx->time_steps_this_frame++;
        ctx->n_time_steps++;
    }
}
