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

constexpr double PLANK = 1.054571817e-34; // Joules per second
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

#if used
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
#endif

    void writePhysicsDetailedLog(const std::string &text, SimulationContext &ctx)
    {
        ctx.num_detailed_file_logs += 1; // Exit after 10K invocations to avoid filling up disk, in Hud.cpp
        auto &stream = physicsDetailedLogStream();
        if (!stream.is_open())
            return;
        stream << text;
        stream.flush();
        if (ctx.num_detailed_file_logs > 100 * 1000)
        {
            std::cout << "\n"
                      << text;
            std::cout << "\n100K lines written to detailed log.  Requesting error screenshot and stopping.\n\n"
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

        const std::size_t idx = static_cast<std::size_t>(particle.index);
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

        const std::size_t idx = static_cast<std::size_t>(particle.index);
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
                        const Particle &p,
                        double total_energy_before_clamp,
                        double kinetic_energy,
                        double potential_energy,
                        const Vec3 &old_vel)
    {
        std::ostringstream oss;
        oss << "\nclamp "
            << (p.type == ELECTRON ? "E" : "P") << p.index
            << std::scientific << std::setprecision(2)
            << " totalE " << total_energy_before_clamp
            << " KE " << kinetic_energy
            << " PE " << potential_energy
            << " limit " << CLAMP_TOTAL_ENERGY
            << " dot(r,v_old) " << dot(p.pos, old_vel)
            << " v old " << std::setprecision(2) << magnitude(old_vel) // << " →" << old_vel
            << " v new " << std::setprecision(2) << magnitude(p.vel)   // << " →" << p.vel
            << enable_plain_vec_format
            << " r " << magnitude(p.pos)
            << " pos" << p.pos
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

    void logParticleHeader(const Particle &p, size_t idx)
    {
        // Add newline every 4 particles for readability
        if (idx % 4 == 0 && idx != 0)
        {
            file_line_g << "\n";
            std::cout << "\n";
        }

        float charge_percent = (p.charge / E_CHARGE) * 100.0f;
        std::ostringstream header;
        header << p.short_name << std::fixed << std::setw(4) << std::setprecision(0)
               << charge_percent << "%";

        appendLines(header.str());
    }

    void logDistanceTraveled(const Particle &p)
    {
        std::ostringstream dist_stream;
        dist_stream << std::scientific << std::setprecision(1)
                    << "  👣 " << format_exp(p.dist_traveled_since_last_log)
                    << "  👣 " << format_exp(p.dist_traveled_prev_step);

        appendLines(dist_stream.str());
    }

    void logForces(const Particle &p, bool show_vec_details)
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
        double total_force_len = append_force_entry("💪", p.total_force);

        if (total_force_len > 1e-24)
        {
            constexpr double RAD_TO_DEG = 180.0 / PI;
            double xy_plane_len = std::hypot(p.total_force[0], p.total_force[1]);
            double azimuth_deg = std::atan2(p.total_force[1], p.total_force[0]) * RAD_TO_DEG;
            double elevation_deg = std::atan2(p.total_force[2], xy_plane_len) * RAD_TO_DEG;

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
        append_force_entry("E", p.electric_force_log);

        // Log magnetic force details
        append_force_entry("dd", p.dipole_dipole_force_log);
        append_force_entry("dimo", p.dipole_with_moving_charge_forces_log);
        append_force_entry("move", p.lorentz_force_log);

        // Log dimo and move to file only (not console)
        // std::string dimo_mag_str = format_exp(magnitude(p.dipole_with_moving_charge_forces_log));
        // cons_line_g << " dimo " << dimo_mag_str << " ⮕" << enable_compact_vec_format << p.dipole_with_moving_charge_forces_log;
        // std::string move_mag_str = format_exp(magnitude(p.lorentz_force_log));
        // cons_line_g << " move " << move_mag_str << " ⮕" << enable_compact_vec_format << p.lorentz_force_log;
    }

    void logPosAndRadius(const Particle &p)
    {
        std::ostringstream pos_vel_stream;
        pos_vel_stream << std::scientific
                       << "  r " << std::setprecision(2) << magnitude(p.pos)
                       << "  Vel " << std::setprecision(2) << format_exp(magnitude(p.vel))
                       << (p.precision_loss_since_last_log ? " ε" : "  ");

        appendLines(pos_vel_stream.str());
    }

    void logEnergy(Particle &p, size_t idx, const SimulationContext &ctx,
                   double &total_ke, double &total_pe, double &total_energy,
                   double &curr_highest_energy, size_t &curr_highest_energy_idx)
    {
        double vel_len = magnitude(p.vel);
        double pos_len = magnitude(p.pos);
        double mvr = p.mass * vel_len * pos_len;
        float planck = static_cast<float>((mvr / PLANK) * 100.0);

        // if (planck > 100)
        // {
        //     p.vel = p.vel * 0.9;
        //     p.clamped = true;
        // }

        double pe = 0.0;
        double ke = 0.5 * p.mass * magnitude_sq(p.vel);
        total_ke += ke;

        double dist_from_center = magnitude(p.pos);
        if (p.type == ELECTRON && dist_from_center > R0_POTENTIAL_WELL)
        {
            // Use average charge, otherwise total energy fluctuation makes it difficult to
            // validate theory that total energy rises due to digital simulation error.
            pe = (K_COULOMB * E_CHARGE * ctx.sum_of_proton_charges) *
                 (1 / R0_POTENTIAL_WELL - 1 / dist_from_center);
            total_pe += pe;
        }

        double energy = pe + ke;
        total_energy += energy;

        if (energy > curr_highest_energy && p.type == ELECTRON)
        {
            curr_highest_energy = energy;
            curr_highest_energy_idx = idx;
        }

        std::ostringstream e_os;
        e_os << std::setprecision(2) << std::scientific
             << " ke " << ke
             << " pe " << pe
             << " te " << energy << (p.clamped ? " >" : "  ")
             << " ℏ " << std::fixed << std::setw(4) << std::setprecision(0) << planck
             << std::scientific << std::setprecision(1);

        file_line_g << e_os.str();
        cons_line_g << e_os.str();
        p.clamped = false;
    }

    void logParticleProximity(const Particle &p, size_t idx, const SimulationContext &ctx,
                              size_t prev_highest_energy_idx, int n_logs)
    {
        // Find nearest particle
        size_t nearest_idx = 0;
        double min_dist_sq = std::numeric_limits<double>::max();
        for (size_t j = 0; j < ctx.particles.size(); ++j)
        {
            if (idx == j)
                continue;
            double dist_sq = magnitude_sq(p.pos - ctx.particles[j].pos);
            if (dist_sq < min_dist_sq)
            {
                min_dist_sq = dist_sq;
                nearest_idx = j;
            }
        }

        // Energy highlight marker
        std::ostringstream highlight;
        highlight << (idx == prev_highest_energy_idx ? " 🚀 " : "    ");
        appendLines(highlight.str());

        // Nearest neighbor info
        std::ostringstream near_info;
        near_info << " Near " << std::setprecision(1) << std::setw(7)
                  << std::sqrt(min_dist_sq) << " to "
                  << ctx.particles[nearest_idx].type_str + std::to_string(nearest_idx);
        appendLines(near_info.str());

        // Angle between position and velocity
        std::ostringstream angle_value;
        angle_value << " ∠" << std::setprecision(1) << std::setw(8) << dot(p.pos, p.vel);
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
    // However, do a full log at least every 10 seconds to maintain context
    static auto last_full_log_time = std::chrono::steady_clock::now();
    auto now = std::chrono::steady_clock::now();
    auto seconds_since_full_log = std::chrono::duration_cast<std::chrono::seconds>(now - last_full_log_time).count();

    bool log_only_closest_pair = false;
    size_t closest_idx1 = 0;
    size_t closest_idx2 = 0;

    if (ctx.dynamic_logging_enabled && ctx.is_proximity_slowed.load() && seconds_since_full_log < DEFAULT_LOG_INTERVAL_S)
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

        auto &p = ctx.particles[i];

        logParticleHeader(p, i);        // Log particle header (type, index, charge)
        logDistanceTraveled(p);         // Log distance traveled since last log and in previous step
        logForces(p, show_vec_details); // Log forces (total, angles, Coulomb, magnetic)

        logPosAndRadius(p); // Log kinematics (position, velocity)

        // Log energy details (KE, PE, total E)
        logEnergy(p, i, ctx, total_ke, total_pe, total_energy, curr_highest_energy, curr_highest_energy_idx);

        // Log proximity and metadata (nearest neighbor, highlight, angle)
        logParticleProximity(p, i, ctx, prev_highest_energy_idx, n_logs);

        // Write logs
        std::string cons_line_str = cons_line_g.str();
        std::string file_line_str = file_line_g.str();
        writePerParticleLog(cons_line_str, p);
        writeAllParticleLog(file_line_str);
        std::cout << cons_line_str << std::flush;

        // Reset per-logging-interval variables
        p.precision_loss_since_last_log = false; // Clear sticky precision loss flag (only cleared here)
        p.dist_traveled_since_last_log = 0.0;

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
            auto &p = ctx.particles[i];
            if (magnitude_sq(p.pos) > DONT_ESCAPE_RADIUS_SQ)
            {
                std::cout << "\tPARTICLE " << i << " EXCEEDED DON'T ESCAPE RADIUS. Setting velocity to zero.  Was: " << p.vel << "\n";
                p.vel = {0.0, 0.0, 0.0};
                p.pos = normalize(p.pos) * DONT_ESCAPE_RADIUS * 0.98;
            }
        }
    }

    static double prev_total_force[8][8];
    static Vec3 prev_force_direction[8][8];

    struct ParticleForceChange
    {
        double force_change;
        double angle_change_deg;
    };

    struct ParticleForceResult
    {
        Vec3 lorentz_f;
        Vec3 total_f_vec;
        double total_f_len;
    };

    struct PairForceInputs
    {
        Particle &p1;
        Particle &p2;
        SimulationContext *ctx;
        double dist;
        Vec3 e_force_vec;
        Vec3 dip_dip_f_on_p2;
        Vec3 dip_f_on_p1_from_p2_moving_q;
        Vec3 dip_f_on_p2_from_p1_moving_q;
        Vec3 B_total_from_p1_at_p2;
        Vec3 B_total_from_p2_at_p1;

        PairForceInputs(Particle &particle1, Particle &particle2, SimulationContext *context)
            : p1(particle1), p2(particle2), ctx(context) {}
    };

    std::array<ParticleForceResult, 2> calculateTotalForces(const PairForceInputs &pfi)
    {
        std::array<ParticleForceResult, 2> forces;

        // Calculate Lorentz forces
        forces[0].lorentz_f = pfi.p1.charge * cross(pfi.p1.vel, pfi.B_total_from_p2_at_p1);
        forces[1].lorentz_f = pfi.p2.charge * cross(pfi.p2.vel, pfi.B_total_from_p1_at_p2);

        // Calculate total force vectors
        forces[0].total_f_vec = (pfi.e_force_vec * -1.0) - pfi.dip_dip_f_on_p2 + pfi.dip_f_on_p1_from_p2_moving_q - pfi.dip_f_on_p2_from_p1_moving_q + forces[0].lorentz_f;
        forces[1].total_f_vec = (pfi.e_force_vec * +1.0) + pfi.dip_dip_f_on_p2 - pfi.dip_f_on_p1_from_p2_moving_q + pfi.dip_f_on_p2_from_p1_moving_q + forces[1].lorentz_f;

        // Calculate magnitudes
        forces[0].total_f_len = magnitude(forces[0].total_f_vec);
        forces[1].total_f_len = magnitude(forces[1].total_f_vec);

        return forces;
    }

    std::array<ParticleForceChange, 2> calculateForceChanges(
        const PairForceInputs &pfi,
        const std::array<ParticleForceResult, 2> &forces)
    {
        std::array<ParticleForceChange, 2> changes{};

        if (pfi.ctx->n_time_steps == 0)
            return changes;

        int idx1 = pfi.p1.index;
        int idx2 = pfi.p2.index;

        double p1_tot_f_prev = prev_total_force[idx1][idx2];
        double p2_tot_f_prev = prev_total_force[idx2][idx1];

        changes[0].force_change = ((forces[0].total_f_len - p1_tot_f_prev) / forces[0].total_f_len) * 100;
        changes[1].force_change = ((forces[1].total_f_len - p2_tot_f_prev) / forces[1].total_f_len) * 100;

        // Calculate p1 direction change
        Vec3 prev_p1_dir = prev_force_direction[idx1][idx2];
        Vec3 curr_p1_dir = normalize(forces[0].total_f_vec);

        double cos_angle = dot(prev_p1_dir, curr_p1_dir);
        cos_angle = std::max(-1.0, std::min(1.0, cos_angle));
        double angle_change_rad = std::acos(cos_angle);
        changes[0].angle_change_deg = angle_change_rad * (180.0 / PI);

        // Calculate p2 direction change
        Vec3 prev_p2_dir = prev_force_direction[idx2][idx1];
        if (magnitude_sq(prev_p2_dir) > 1e-30)
        {
            Vec3 curr_p2_dir = normalize(forces[1].total_f_vec);
            cos_angle = dot(prev_p2_dir, curr_p2_dir);
            cos_angle = std::max(-1.0, std::min(1.0, cos_angle));
            angle_change_rad = std::acos(cos_angle);
            changes[1].angle_change_deg = angle_change_rad * (180.0 / PI);
        }

        return changes;
    }

    bool shouldLogPairAnomalies(
        const PairForceInputs &pfi,
        double v1_len,
        double v2_len,
        bool p1_reached_v_threshold,
        bool p2_reached_v_threshold,
        bool p1_planck_exceeded,
        bool p2_planck_exceeded,
        const std::array<ParticleForceChange, 2> &f_changes)
    {
        constexpr double FEMTOMETER = 1e-15;
        constexpr double CLOSE = 5 * FEMTOMETER;
        constexpr double FORCE_CHANGE_THRESHOLD = 50.0;
        constexpr double DIRECTION_CHANGE_THRESHOLD_DEG = 25.0;

        bool should_log = pfi.dist < 2 * FEMTOMETER;

        // Velocity > 100c
        should_log = should_log || ((v1_len > C * 100) && (pfi.dist < CLOSE));
        should_log = should_log || ((v2_len > C * 100) && (pfi.dist < CLOSE));

        // 90% c threshold
        should_log = should_log || ((pfi.dist < CLOSE) && (p1_reached_v_threshold || p2_reached_v_threshold));

        // Planck energy > 100
        should_log = should_log || ((pfi.dist < CLOSE) && (p1_planck_exceeded || p2_planck_exceeded));

        // Force magnitude changes > 50%
        should_log = should_log || ((pfi.dist < CLOSE) && (pfi.dist < 5e-15) && (f_changes[0].force_change > FORCE_CHANGE_THRESHOLD));
        should_log = should_log || ((pfi.dist < CLOSE) && (pfi.dist < 5e-15) && (f_changes[1].force_change > FORCE_CHANGE_THRESHOLD));

        // Force direction changes > 25°
        should_log = should_log || ((pfi.dist < 5e-15) && (f_changes[0].angle_change_deg > DIRECTION_CHANGE_THRESHOLD_DEG));
        should_log = should_log || ((pfi.dist < 5e-15) && (f_changes[1].angle_change_deg > DIRECTION_CHANGE_THRESHOLD_DEG));

        return should_log;
    }

    void formatThresholdWarnings(
        std::ostringstream &text,
        PairForceInputs &pfi,
        double v1_len,
        double v2_len,
        float p1_planck,
        float p2_planck,
        bool p1_reached_v_threshold,
        bool p2_reached_v_threshold,
        bool p1_planck_exceeded,
        bool p2_planck_exceeded)
    {
        if (p1_reached_v_threshold)
        {
            pfi.p1.has_logged_90_percent_c = true;
            std::ostringstream warning;
            warning << "\n🚨 SPEED THRESHOLD: " << pfi.p1.short_name
                    << " reached " << std::fixed << std::setprecision(2)
                    << (v1_len / C * 100.0) << "% of speed of light"
                    << " (v = " << std::scientific << std::setprecision(3) << v1_len << " m/s)\n";
            text << warning.str();
            writePerParticleDetailLog(warning.str(), pfi.p1);
        }
        if (p2_reached_v_threshold)
        {
            pfi.p2.has_logged_90_percent_c = true;
            std::ostringstream warning;
            warning << "\n🚨 SPEED THRESHOLD: " << pfi.p2.short_name
                    << " reached " << std::fixed << std::setprecision(2)
                    << (v2_len / C * 100.0) << "% of speed of light"
                    << " (v = " << std::scientific << std::setprecision(3) << v2_len << " m/s)\n";
            text << warning.str();
            writePerParticleDetailLog(warning.str(), pfi.p2);
        }
        if (p1_planck_exceeded)
        {
            pfi.p1.has_logged_planck_threshold = true;
            std::ostringstream warning;
            warning << "\n⚛️  PLANCK THRESHOLD: " << pfi.p1.short_name
                    << " exceeded quantum boundary (ℏ = " << std::fixed << std::setprecision(1)
                    << p1_planck << "%)\n";
            text << warning.str();
            writePerParticleDetailLog(warning.str(), pfi.p1);
        }
        if (p2_planck_exceeded)
        {
            pfi.p2.has_logged_planck_threshold = true;
            std::ostringstream warning;
            warning << "\n⚛️  PLANCK THRESHOLD: " << pfi.p2.short_name
                    << " exceeded quantum boundary (ℏ = " << std::fixed << std::setprecision(1)
                    << p2_planck << "%)\n";
            text << warning.str();
            writePerParticleDetailLog(warning.str(), pfi.p2);
        }
    }

    void formatDetailedPairLog(
        std::ostringstream &text,
        const PairForceInputs &pfi,
        double v1_len,
        double v2_len,
        float p1_planck,
        float p2_planck,
        const std::array<ParticleForceResult, 2> &forces,
        const std::array<ParticleForceChange, 2> &f_changes)
    {
        using std::fixed;
        using std::noshowpos;
        using std::scientific;
        using std::showpos;

        double p1_dist_trav = pfi.p1.dist_traveled_prev_step;
        double p2_dist_trav = pfi.p2.dist_traveled_prev_step;
        float p1_q_perc = (pfi.p1.charge / E_CHARGE) * 100.0f;
        float p2_q_perc = (pfi.p2.charge / E_CHARGE) * 100.0f;

        // Calculate force direction relative to position (radial vs tangential)
        double p1_force_pos_dot = dot(normalize(pfi.p1.pos), normalize(forces[0].total_f_vec));
        double p2_force_pos_dot = dot(normalize(pfi.p2.pos), normalize(forces[1].total_f_vec));

        text.imbue(std::locale(""));
        text << pfi.p1.short_name << "↔" << pfi.p2.short_name
             << scientific << setprecision(3) << enable_plain_vec_format
             << " near " << pfi.dist
             << " ⚡" << setw(7) << fixed << p1_q_perc << "  v " << setw(6) << (v1_len / C) << " 👣 " << scientific << setw(8) << p1_dist_trav << "  ℏ " << fixed << setw(6) << p1_planck
             << " ⚡" << setw(7) << fixed << p2_q_perc << "  v " << setw(6) << (v2_len / C) << " 👣 " << scientific << setw(8) << p2_dist_trav << "  ℏ " << fixed << setw(6) << p2_planck << scientific << setprecision(3)
             << "  " << pfi.p1.short_name << " 💪 " << forces[0].total_f_len << scientific << "  Δ ∠ " << fixed << setw(5) << f_changes[0].angle_change_deg << " °  ∠ " << fixed << showpos << p1_force_pos_dot << noshowpos << scientific
             << "  " << pfi.p2.short_name << " 💪 " << forces[1].total_f_len << scientific << "  Δ ∠ " << fixed << setw(5) << f_changes[1].angle_change_deg << " °  ∠ " << fixed << showpos << p2_force_pos_dot << noshowpos << scientific
             << "  Dd " << magnitude(pfi.dip_dip_f_on_p2)
             << "  E " << magnitude(pfi.e_force_vec)
             << "  Dmc " << magnitude(pfi.dip_f_on_p2_from_p1_moving_q) << " " << magnitude(pfi.dip_f_on_p1_from_p2_moving_q)
             << "  Lor " << magnitude(forces[0].lorentz_f) << " " << magnitude(forces[1].lorentz_f)
             << "   dt " << pfi.ctx->time_step_duration << "  " << setw(11) << pfi.ctx->n_time_steps
             << "\n";
    }

    std::string formatParticleSpecificInfo(
        const Particle &p,
        const std::string &other_short_name,
        const PairForceInputs &pfi,
        const ParticleForceResult &force,
        const ParticleForceChange &f_change,
        double v_len,
        float planck)
    {
        using std::fixed;
        using std::noshowpos;
        using std::scientific;
        using std::setprecision;
        using std::setw;
        using std::showpos;

        // Determine which particle we're formatting to extract correct dipole forces
        bool is_p1 = (&p == &pfi.p1);

        // Extract dipole forces for this particle
        Vec3 dipole_dipole_f = is_p1 ? (pfi.dip_dip_f_on_p2 * -1.0) : pfi.dip_dip_f_on_p2;
        Vec3 dipole_moving_charge_f = is_p1
                                          ? (pfi.dip_f_on_p1_from_p2_moving_q - pfi.dip_f_on_p2_from_p1_moving_q)
                                          : (pfi.dip_f_on_p2_from_p1_moving_q - pfi.dip_f_on_p1_from_p2_moving_q);

        double force_pos_dot = dot(normalize(p.pos), normalize(force.total_f_vec));

        std::ostringstream text;
        text.imbue(std::locale("")); // Causes commas in the number of time steps.
        text << "  " << p.short_name << "↔" << other_short_name
             << scientific << setprecision(3) << enable_plain_vec_format
             << " near " << pfi.dist
             << " ⚡" << setw(7) << fixed << ((p.charge / E_CHARGE) * 100.0f)
             << "  v " << setw(6) << setprecision(1) << (v_len / C)
             << " 👣 " << scientific << setw(8) << setprecision(2) << p.dist_traveled_prev_step
             << "  ℏ " << fixed << setw(6) << setprecision(0) << planck
             << scientific << setprecision(3) << enable_plain_vec_format
             << "  r " << magnitude(p.pos) << " ⮕" << p.pos << setprecision(2)
             << "  💪 " << force.total_f_len << setprecision(3)
             << "  Δ% " << fixed << setw(5) << setprecision(3) << f_change.force_change
             << "  Δ ∠ " << fixed << setw(5) << setprecision(3) << f_change.angle_change_deg << " °"
             << "  ∠ " << fixed << showpos << setprecision(3) << force_pos_dot << noshowpos
             << scientific << setprecision(3)
             << "  Dd " << magnitude(dipole_dipole_f) << scientific << setprecision(2)
             << "  E " << magnitude(pfi.e_force_vec)
             << "  Dmc " << magnitude(dipole_moving_charge_f)
             << "  Lor " << magnitude(force.lorentz_f) << setprecision(1)
             << "  dt " << pfi.ctx->time_step_duration << "  " << std::setw(11) << pfi.ctx->n_time_steps;
        return text.str();
    }

    /*
        ANOMALY DETECTION LOGGING

        Checks for and logs concerning physical conditions during pair force calculations.

        The detailed logging will now automatically trigger when:
        - Distance < 1 femtometer
        - Velocity > 100c
        - Force magnitude changes > 50%
        - Force direction changes > 25°
        - Planck energy > 100

    */
    std::array<ParticleForceResult, 2> maybeLogPairDetailsWhenClose(PairForceInputs &pfi)
    {
        // Calculate particle velocities and Planck energies
        double v1_len = magnitude(pfi.p1.vel);
        double v2_len = magnitude(pfi.p2.vel);

        double p1_pos_len = magnitude(pfi.p1.pos);
        double p2_pos_len = magnitude(pfi.p2.pos);
        double p1_mvr = pfi.p1.mass * v1_len * p1_pos_len;
        double p2_mvr = pfi.p2.mass * v2_len * p2_pos_len;
        float p1_planck = static_cast<float>((p1_mvr / PLANK) * 100.0);
        float p2_planck = static_cast<float>((p2_mvr / PLANK) * 100.0);

        // Check threshold conditions
        constexpr float PLANCK_THRESHOLD = 100.0;
        bool p1_reached_v_threshold = !pfi.p1.has_logged_90_percent_c && (v1_len >= SPEED_THRESHOLD);
        bool p2_reached_v_threshold = !pfi.p2.has_logged_90_percent_c && (v2_len >= SPEED_THRESHOLD);
        bool p1_planck_exceeded = !pfi.p1.has_logged_planck_threshold && (p1_planck > PLANCK_THRESHOLD);
        bool p2_planck_exceeded = !pfi.p2.has_logged_planck_threshold && (p2_planck > PLANCK_THRESHOLD);

        // Calculate total forces on each particle
        std::array<ParticleForceResult, 2> forces = calculateTotalForces(pfi);

        // Calculate force changes from previous timestep
        std::array<ParticleForceChange, 2> f_changes = calculateForceChanges(pfi, forces);

        // Determine if we should log
        bool should_log = shouldLogPairAnomalies(pfi, v1_len, v2_len,
                                                 p1_reached_v_threshold, p2_reached_v_threshold,
                                                 p1_planck_exceeded, p2_planck_exceeded,
                                                 f_changes);

        if (should_log)
        {
            // Change screenshot interval to 1 second when anomalies are detected
            pfi.ctx->screenshot_interval_seconds.store(1);

            std::ostringstream text;

            // Format threshold warnings and update flags
            formatThresholdWarnings(text, pfi, v1_len, v2_len, p1_planck, p2_planck,
                                    p1_reached_v_threshold, p2_reached_v_threshold,
                                    p1_planck_exceeded, p2_planck_exceeded);

            // Format detailed pair log
            formatDetailedPairLog(text, pfi, v1_len, v2_len, p1_planck, p2_planck, forces, f_changes);

            // Write to detailed log file
            writePhysicsDetailedLog(text.str(), *pfi.ctx);

            // Write to console if threshold crossed
            if (p1_planck_exceeded || p1_reached_v_threshold || p2_planck_exceeded || p2_reached_v_threshold)
            {
                cout << text.str() << "\n";
            }

            // Particle 1's specific information
            std::string p1_info = formatParticleSpecificInfo(pfi.p1, pfi.p2.short_name, pfi, forces[0], f_changes[0], v1_len, p1_planck);
            writePerParticleDetailLog(p1_info + "\n", pfi.p1);

            // Particle 2's specific information
            std::string p2_info = formatParticleSpecificInfo(pfi.p2, pfi.p1.short_name, pfi, forces[1], f_changes[1], v2_len, p2_planck);
            writePerParticleDetailLog(p2_info + "\n", pfi.p2);
        }
        return forces;
    }

    void maybeLogPairDetails(PairForceInputs &pfi)
    {
        if (pfi.ctx->particles.size() > 8)
            return;

        std::array<ParticleForceResult, 2> forces;

        if (pfi.dist < 5e-15)
        {
            forces = maybeLogPairDetailsWhenClose(pfi);
        }
        else
        {
            forces = calculateTotalForces(pfi);
        }

        // Update force history for next comparison
        int idx1 = pfi.p1.index;
        int idx2 = pfi.p2.index;
        prev_total_force[idx1][idx2] = forces[0].total_f_len;
        prev_total_force[idx2][idx1] = forces[1].total_f_len;
        prev_force_direction[idx1][idx2] = normalize(forces[0].total_f_vec);
        prev_force_direction[idx2][idx1] = normalize(forces[1].total_f_vec);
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
              - In calcPairForces: accumulate B-field contributions into p.B_field
              - In calcEnergyForParticle: apply Lorentz force F = q(v × B_total)
    */
    double calcPairForces(Particle &p1, Particle &p2, SimulationContext *ctx)
    {
        PairForceInputs pfi(p1, p2, ctx);
        Vec3 dist_vec = p2.pos - p1.pos;
        double distance_len_sq = magnitude_sq(dist_vec);

        /*
            ELECTRIC FORCE (Coulomb force between instantaneous particle charges)
        */
        constexpr double FORCE_SOFTENING_FACTOR_SQ = 1e-30;
        double dist_len_sq_safe = distance_len_sq + FORCE_SOFTENING_FACTOR_SQ;
        double dist_len_safe = std::sqrt(dist_len_sq_safe);
        Vec3 unit_dist_vec = dist_vec / dist_len_safe;
        pfi.dist = dist_len_safe;

        double e_force_scalar = (K_COULOMB * p1.charge * p2.charge) / dist_len_sq_safe;
        pfi.e_force_vec = unit_dist_vec * e_force_scalar;

        p1.e_force -= pfi.e_force_vec;
        p2.e_force += pfi.e_force_vec;

        // Track force sources for visualization
        Vec3 force_on_p1 = pfi.e_force_vec * -1.0;
        Vec3 force_on_p2 = pfi.e_force_vec;
        // Force on p1 comes FROM p2
        if (p2.type == PROTON)
        {
            p1.e_force_from_protons += force_on_p1;
        }
        else
        {
            p1.e_force_from_elctrns += force_on_p1;
        }
        // Force on p2 comes FROM p1
        if (p1.type == PROTON)
        {
            p2.e_force_from_protons += force_on_p2;
        }
        else
        {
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

        double p1_moment_dot_rhat = dot(p1_dipole_moment, unit_dist_vec);
        double p2_moment_dot_rhat = dot(p2_dipole_moment, unit_dist_vec);
        double mu1_dot_mu2 = dot(p1_dipole_moment, p2_dipole_moment);

        double softened_distance_to_the_fourth = dist_len_sq_safe * dist_len_sq_safe;
        double dipole_force_prefactor = (3.0 * K_MAGNETIC) / softened_distance_to_the_fourth;

        // Force components from dipole-dipole interaction (see Jackson EM, eq. 5.58)
        Vec3 dipole_component_1 = p2_dipole_moment * p1_moment_dot_rhat;
        Vec3 dipole_component_2 = p1_dipole_moment * p2_moment_dot_rhat;
        Vec3 dipole_component_3 = unit_dist_vec * mu1_dot_mu2;
        Vec3 dipole_component_4 = unit_dist_vec * (-5.0 * p1_moment_dot_rhat * p2_moment_dot_rhat);

        Vec3 net_dipole_components = dipole_component_1 + dipole_component_2 +
                                     dipole_component_3 + dipole_component_4;

        pfi.dip_dip_f_on_p2 = net_dipole_components * dipole_force_prefactor;

        p1.dipole_dipole_force -= pfi.dip_dip_f_on_p2;
        p2.dipole_dipole_force += pfi.dip_dip_f_on_p2;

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
                F₂ = (μ₀/4π) × (q₁/r³) × [3(μ₂ × v₁)·r̂ r̂ - (μ₂ × v₁)]

            References:
            https://en.wikipedia.org/wiki/Biot%E2%80%93Savart_law#Point_charge_at_constant_vel

            https://en.wikipedia.org/wiki/Magnetic_dipole#Forces_between_two_magnetic_dipoles
        */
        double softened_distance_cubed = dist_len_safe * dist_len_sq_safe;
        double inverse_softened_distance_cubed = 1.0 / softened_distance_cubed;

        // Force on p2's dipole from p1's moving charge B-field
        Vec3 mu2_cross_v1 = cross(p2_dipole_moment, p1.vel);
        double mu2_cross_v1_dot_rhat = dot(mu2_cross_v1, unit_dist_vec);
        double charge_field_coeff_p1 = K_MAGNETIC * p1.charge * inverse_softened_distance_cubed;
        pfi.dip_f_on_p2_from_p1_moving_q =
            (mu2_cross_v1 - 3.0 * mu2_cross_v1_dot_rhat * unit_dist_vec) * charge_field_coeff_p1;

        p2.dipole_with_moving_charge_forces += pfi.dip_f_on_p2_from_p1_moving_q;
        p1.dipole_with_moving_charge_forces -= pfi.dip_f_on_p2_from_p1_moving_q;

        // Force on p1's dipole from p2's moving charge B-field
        Vec3 unit_vec_from_p2_to_p1 = -1.0 * unit_dist_vec;
        Vec3 mu1_cross_v2 = cross(p1_dipole_moment, p2.vel);
        double mu1_cross_v2_dot_rhat = dot(mu1_cross_v2, unit_vec_from_p2_to_p1);
        double charge_field_coeff_p2 = K_MAGNETIC * p2.charge * inverse_softened_distance_cubed;
        pfi.dip_f_on_p1_from_p2_moving_q =
            (mu1_cross_v2 - 3.0 * mu1_cross_v2_dot_rhat * unit_vec_from_p2_to_p1) * charge_field_coeff_p2;

        p1.dipole_with_moving_charge_forces += pfi.dip_f_on_p1_from_p2_moving_q;
        p2.dipole_with_moving_charge_forces -= pfi.dip_f_on_p1_from_p2_moving_q;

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
        Vec3 dipole_field_projection_from_p1 = 3.0 * p1_moment_dot_rhat * unit_dist_vec;
        Vec3 B_dipole_from_p1_at_p2 = (K_MAGNETIC / softened_distance_cubed) *
                                      (dipole_field_projection_from_p1 - p1_dipole_moment);

        // B-field at p2's location from p1's moving charge (Biot-Savart)
        Vec3 B_biot_savart_from_p1_at_p2 = (K_MAGNETIC * p1.charge / dist_len_sq_safe) *
                                           cross(p1.vel, unit_dist_vec);

        // Total B-field at p2 from p1 (both dipole and moving charge contributions)
        pfi.B_total_from_p1_at_p2 = B_dipole_from_p1_at_p2 + B_biot_savart_from_p1_at_p2;
        p2.B_field += pfi.B_total_from_p1_at_p2;

        // B-field at p1's location from p2's dipole
        Vec3 dipole_field_projection_from_p2 = 3.0 * p2_moment_dot_rhat * unit_vec_from_p2_to_p1;
        Vec3 B_dipole_from_p2_at_p1 = (K_MAGNETIC / softened_distance_cubed) *
                                      (dipole_field_projection_from_p2 - p2_dipole_moment);

        // B-field at p1's location from p2's moving charge (Biot-Savart)
        Vec3 B_biot_savart_from_p2_at_p1 = (K_MAGNETIC * p2.charge / dist_len_sq_safe) *
                                           cross(p2.vel, unit_vec_from_p2_to_p1);

        // Total B-field at p1 from p2 (both dipole and moving charge contributions)
        pfi.B_total_from_p2_at_p1 = B_dipole_from_p2_at_p1 + B_biot_savart_from_p2_at_p1;
        p1.B_field += pfi.B_total_from_p2_at_p1;

        // Log details near singularities
        maybeLogPairDetails(pfi);
        return distance_len_sq;
    }

    void applyEnergyClamping(Particle &p, SimulationContext &ctx)
    {
        return;
        if (p.type == ELECTRON)
        {
            // Energy calculations and clamping
            double ke = 0.5 * p.mass * magnitude_sq(p.vel);
            double total_energy = ke;
            double pe = 0;
            double r = magnitude(p.pos);
            if (r > R0_POTENTIAL_WELL)
            {
                pe = (K_COULOMB * E_CHARGE * ctx.sum_of_proton_charges) *
                     (1.0 / R0_POTENTIAL_WELL - 1.0 / r);
                total_energy += pe;

                // Energy clamping to prevent escape
                if (dot(p.pos, p.vel) > 0.0)
                {
                    if (total_energy > CLAMP_TOTAL_ENERGY)
                    {
                        Vec3 old_vel = p.vel;
                        p.vel = p.vel * 0.8;
                        p.clamped = true;
                        logEnergyClamp(ctx, p, total_energy, ke, pe, old_vel);
                    }
                }
            }
        }
    }

    void calcEnergyForParticle(Particle &p, SimulationContext &ctx, double dt)
    {
        /*
            MAGNETIC INTERACTIONS part 4 (continued): Apply Lorentz Force
            =============================================================

            Now that p.B_field contains the superposition of all B-field contributions
            from all other particles (both their dipoles and moving charges), we apply
            the Lorentz force:

            F_Lorentz = q(v × B_total)

            This accounts for:
                - Interaction 3: Force on this moving charge from other particles' DIPOLE fields
                - Interaction 4: Force on this moving charge from other particles' MOVING CHARGE fields
        */

        p.lorentz_force = p.charge * cross(p.vel, p.B_field);
        // Total force from electric and magnetic sources
        p.total_force = p.e_force + p.dipole_dipole_force + p.dipole_with_moving_charge_forces + p.lorentz_force;

        // Save for logging
        p.electric_force_log = p.e_force;
        p.dipole_with_moving_charge_forces_log = p.dipole_with_moving_charge_forces;
        p.dipole_dipole_force_log = p.dipole_dipole_force;
        p.lorentz_force_log = p.lorentz_force;
        p.B_field_log = p.B_field;

#if used
        // Dipole force anomaly detection
        double dipole_forces_len = magnitude(p.dipole_with_moving_charge_forces_log);
        double dipole_force_len = magnitude(p.dipole_dipole_force_log);
        if (dipole_force_len > 0.0 && dipole_forces_len > 0)
        {
            double ratio = dipole_force_len / dipole_forces_len;
            constexpr double DIPOLE_FORCE_ANOMALY_RATIO = 10.0;
            if (ratio > DIPOLE_FORCE_ANOMALY_RATIO)
            {
                ctx.num_detailed_file_logs += 1;
                std::ostringstream oss;
                oss << "dipole-force-anomaly\n"
                    << (p.type == ELECTRON ? "E" : "P") << p.index << std::scientific << std::setprecision(1)
                    << " dipole_dipole_force " << dipole_force_len << " ⮕" << p.dipole_dipole_force_log
                    << "\n dipole_with_moving_charge_forces (total) " << dipole_forces_len << " ⮕" << p.dipole_with_moving_charge_forces_log
                    << "\n moving_charge_force " << magnitude(p.moving_charge_force_log) << " ⮕" << p.moving_charge_force_log
                    << "\n lorentz_force " << magnitude(lorentz_force) << " ⮕" << lorentz_force
                    << "\n ratio " << ratio
                    << "\n sim_time " << ctx.simulation_time
                    << " steps " << ctx.n_time_steps.load()
                    << "\n  Requesting error screenshot and exiting.\n";
                std::cout << oss.str();
                ctx.should_save_error_screenshot = true;
                ctx.run_physics_calc_thread = false;
                return;
            }
        }
#endif

#if !CALCULATE_MAGNET_DIR_IN_RENDER_THREAD
        // Update magnetic dipole direction to align with local B-field
        constexpr double MAGNET_DIR_MIN_FIELD_SQ = 1e-28;
        constexpr double MAGNET_DIR_SMOOTH_ALPHA = 0.15;
        constexpr double MAGNET_DIR_MIN_BLEND_NORM_SQ = 1e-30;

        double B_field_mag_sq = magnitude_sq(p.B_field);
        if (B_field_mag_sq > MAGNET_DIR_MIN_FIELD_SQ)
        {
            Vec3 desired_dir = normalize(p.B_field);
            Vec3 blended_dir = p.magnet_dir * (1.0 - MAGNET_DIR_SMOOTH_ALPHA) +
                               desired_dir * MAGNET_DIR_SMOOTH_ALPHA;
            double blended_mag_sq = magnitude_sq(blended_dir);
            if (blended_mag_sq > MAGNET_DIR_MIN_BLEND_NORM_SQ)
            {
                p.magnet_dir = normalize(blended_dir);
            }
            else
            {
                p.magnet_dir = desired_dir;
            }
        }
#endif

        // Update visualization force components
        p.e_f_from_elctrns_for_vis = p.e_force_from_elctrns;
        p.e_f_from_protons_for_vis = p.e_force_from_protons;

        // Integrate motion: F = ma → a = F/m
        Vec3 accel = p.total_force / p.mass;
        p.vel = p.vel + accel * dt;

        p.prev_pos = p.pos;
        Vec3 dist = p.vel * dt;
        p.pos = p.pos + dist;
        Vec3 actual_dist = p.pos - p.prev_pos;

        // Set a flag when position wasn't updated because lack of precision.  Causes: dt too small and or velocity too small.
        double expected_dist_len = magnitude(dist);
        double actual_dist_len = magnitude(actual_dist);
        p.dist_traveled_prev_step = actual_dist_len;
        p.dist_traveled_since_last_log += actual_dist_len;
        p.precision_loss_prev_step = expected_dist_len > 1e-30 && actual_dist_len == 0.0;
        if (p.precision_loss_prev_step)
        {
            p.precision_loss_since_last_log = true; // Sticky flag - only cleared by interval logger
        }

        applyEnergyClamping(p, ctx);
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

        for (auto &p : ctx->particles)
        {
            p.e_force = {0, 0, 0};
            p.dipole_with_moving_charge_forces = {0, 0, 0};
            p.e_force_from_elctrns = {0, 0, 0};
            p.e_force_from_protons = {0, 0, 0};
            p.B_field = {0, 0, 0};
            p.dipole_dipole_force = {0, 0, 0};
            current_phase = 2.0 * PI * p.frequency * sim_time + p.phase_offset;
            p.charge = p.base_charge * (1.0 + cos(current_phase));
            p.magnet_strength = p.base_magnet * (1.0 + cos(current_phase + PI));
            p.prev_total_force = p.total_force;
        }

        double min_dist_sq_this_step = std::numeric_limits<double>::max();
        size_t closest_idx1 = 0;
        size_t closest_idx2 = 0;

        for (size_t i = 0; i < ctx->particles.size(); ++i)
        {
            for (size_t j = i + 1; j < ctx->particles.size(); ++j)
            {
                auto &p2 = ctx->particles[j];
                auto &p1 = ctx->particles[i];
                double distance_len_sq = calcPairForces(p1, p2, ctx);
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
            constexpr double PROXIMITY_SLOWDOWN_FACTOR = 0.01; // Slow down to 1% of DEFAULT_TIME_STEP when very close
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
            auto &p = ctx->particles[particle_idx];
            calcEnergyForParticle(p, *ctx, dt);
        }

        enforceEscapeRadius(*ctx);

        sim_time += dt;
        ctx->simulation_time = sim_time;
        ctx->time_steps_this_frame++;
        ctx->n_time_steps++;
    }
}
