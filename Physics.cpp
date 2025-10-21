#include "Physics.h"
#include "Constants.h"
#include "Vector.h"
#include "ThreadPool.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <csignal>
#include <cmath>
#include <ctime>
#include <fstream>
#include <iomanip>
#include <limits>
#include <memory>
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
constexpr double R0_POTENTIAL_WELL = 9e-14;  // Like mgh , height is based on the radius of the planet.
constexpr double CLAMP_TOTAL_ENERGY = 1e-14; // Trial and error

// Helper to format a double with single-digit exponent when possible
static std::string format_exp(double val)
{
    std::ostringstream oss;
    oss << std::scientific << std::setprecision(2) << val;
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

    std::string makePhysicsLogFilename()
    {
        ensureLogDirectoryExists();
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
        oss << std::put_time(tm_ptr, "%Y%m%d-%H%M%S") << ".log";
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

    void writePhysicsDetailedLog(const std::string &text)
    {
        auto &stream = physicsDetailedLogStream();
        if (!stream.is_open())
            return;
        stream << text;
        stream.flush();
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

        if (!stream_initialized[idx]) // || !streams[idx].is_open())
        {
            std::filesystem::path file_path = particleLogBaseDir();
            file_path /= (std::string(particle.type == ELECTRON ? "e" : "p") + std::to_string(particle.index) + ".log");
            // if (streams[idx].is_open())
            // {
            //     streams[idx].close();
            // }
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

    void logEnergyClamp(SimulationContext &ctx,
                        const Particle &p,
                        double total_energy_before_clamp,
                        double kinetic_energy,
                        double potential_energy,
                        const Vec3 &old_vel)
    {
        ctx.num_detailed_file_logs.fetch_add(1); // For logging / debug.  Exit after 10K invocations to avoid filling up disk.
        Vec3 pos = vload(p.pos);
        Vec3 curr_vel = vload(p.vel);
        std::ostringstream oss;
        oss << "clamp "
            << (p.type == ELECTRON ? "E" : "P") << p.index
            << std::scientific << std::setprecision(2)
            << " totalE " << total_energy_before_clamp
            << " KE " << kinetic_energy
            << " PE " << potential_energy
            << " limit " << CLAMP_TOTAL_ENERGY
            << " dot(r,v_old) " << dot(pos, old_vel)
            << " v old " << magnitude(old_vel) << " →" << old_vel
            << " v new " << magnitude(curr_vel) << " →" << curr_vel
            << enable_plain_vec_format
            // << " pos" << p.pos
            << std::fixed
            << " steps " << ctx.n_time_steps.load()
            << "\n";
        writePhysicsDetailedLog(oss.str());
    }

} // namespace

// Invoked from RenderLoop.cpp every 10? seconds.
void logParticleState(SimulationContext &ctx, int current_log_interval_ms)
{
    static int n_logs = 0;
    n_logs += 1;

    double curr_highest_energy = 0.0;
    size_t curr_highest_energy_idx = 0;
    static size_t prev_highest_energy_idx = 0;

    double total_energy = 0.0;
    double total_ke = 0.0;
    double total_pe = 0.0;

    bool show_vec_details = ctx.log_vector_details_to_console.load();

    for (size_t i = 0; i < ctx.particles.size(); ++i)
    {
        std::ostringstream file_line;
        std::ostringstream cons_line;
        auto &p = ctx.particles[i];
        Vec3 pos = vload(p.pos);
        Vec3 vel = vload(p.vel);
        float charge_percent = (p.charge / E_CHARGE) * 100.0f;
        auto append_lines = [&](std::string append_text)
        {
            file_line << append_text;
            cons_line << append_text;
        };
        if (i % 4 == 0)
        {
            if (i != 0)
                append_lines("\n");
        }

        std::ostringstream header;
        header << p.type_str << i << std::fixed
               << std::setw(4) << std::setprecision(0) << charge_percent << "%"
               << std::setprecision(2) << std::scientific;
        append_lines(header.str());

        auto append_force_entry = [&](const std::string &label, const Vec3 &vec)
        {
            double mag_vec = magnitude(vec);
            std::string mag_str = format_exp(magnitude(vec));
            file_line << " " << label << " " << mag_str << " ⮕" << enable_compact_vec_format << vec;
            cons_line << " " << label << " " << mag_str;
            if (show_vec_details)
            {
                cons_line << " ⮕" << enable_compact_vec_format << vec;
            }
            return mag_vec;
        };

        Vec3 total_force_vec = vload(p.total_force);
        double total_force_mag = append_force_entry("tot", total_force_vec);

        // log the angle of a force.
        if (total_force_mag > 1e-24)
        {
            constexpr double RAD_TO_DEG = 180.0 / PI;
            double xy_plane_mag = std::hypot(total_force_vec[0], total_force_vec[1]);
            double azimuth_deg = std::atan2(total_force_vec[1], total_force_vec[0]) * RAD_TO_DEG;
            double elevation_deg = std::atan2(total_force_vec[2], xy_plane_mag) * RAD_TO_DEG;
            std::ostringstream angles;
            angles << std::fixed << std::setprecision(0)
                   << " ang " << std::setw(4) << azimuth_deg << "/" << std::setw(4) << elevation_deg
                   << std::scientific << std::setprecision(2);
            file_line << angles.str();
            if (show_vec_details)
                cons_line << angles.str();
        }
        else
        {
            file_line << " ang  ---/ ---";
            if (show_vec_details)
                cons_line << " ang  ---/ ---";
        }

        if (ctx.log_coulomb_details.load())
        {
            append_force_entry("elF", vload(p.electric_force_log));
        }

        if (ctx.log_magnet_details.load())
        {
            Vec3 dipole_force_log = vload(p.dipole_dipole_force_log);
            append_force_entry("dipo", dipole_force_log);
            // Log dimo and move to file only (not console)
            Vec3 dipole_move_log = vload(p.dipole_with_moving_charge_forces_log);
            std::string dimo_mag_str = format_exp(magnitude(dipole_move_log));
            file_line << " dimo " << dimo_mag_str << " ⮕" << enable_compact_vec_format << dipole_move_log;
            Vec3 lorentz_force_log = vload(p.lorentz_force_log);
            std::string move_mag_str = format_exp(magnitude(lorentz_force_log));
            file_line << " move " << move_mag_str << " ⮕" << enable_compact_vec_format << lorentz_force_log;
        }

        double vel_mag = magnitude(vel);
        double pos_mag = magnitude(pos);
        std::ostringstream pos_vel_stream;
        pos_vel_stream << std::scientific
                       << "  r " << std::setprecision(2) << pos_mag
                       << "  Vel " << std::setprecision(2) << format_exp(vel_mag);
        append_lines(pos_vel_stream.str());

        if (ctx.log_energy_details.load())
        {
            double mvr = p.mass * vel_mag * pos_mag;
            float planck = static_cast<float>((mvr / PLANK) * 100.0);
            if (planck > 100)
            {
                Vec3 new_vel = vel * 0.9;
                vstore(p.vel, new_vel);
                vel = new_vel;
                vel_mag = magnitude(vel);
                p.clamped = true;
            }
            double pe = 0.0;
            double ke = 0.5 * p.mass * magnitude_sq(vel);
            total_ke += ke;
            double dist_from_center = magnitude(pos);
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
                curr_highest_energy_idx = i;
            }

            std::ostringstream e_os;
            e_os << std::setprecision(2) << std::scientific
                 << "  ke " << ke
                 << "  pe " << pe
                 << "  e " << energy << (p.clamped ? " >" : "  ")
                 << "  ℏ " << std::fixed << std::setw(3) << std::setprecision(0) << planck
                 << std::scientific << std::setprecision(2);
            append_lines(e_os.str());
            p.clamped = false;
        }

        std::ostringstream highlight;
        highlight << (i == prev_highest_energy_idx ? "⚡" : "  ");
        append_lines(highlight.str());

        size_t nearest_idx = 0;
        double min_dist_sq = std::numeric_limits<double>::max();
        for (size_t j = 0; j < ctx.particles.size(); ++j)
        {
            if (i == j)
                continue;
            Vec3 other_pos = vload(ctx.particles[j].pos);
            double dist_sq = magnitude_sq(pos - other_pos);
            if (dist_sq < min_dist_sq)
            {
                min_dist_sq = dist_sq;
                nearest_idx = j;
            }
        }
        double nearest_dist = std::sqrt(min_dist_sq);
        const auto &nearest_p = ctx.particles[nearest_idx];
        file_line << " Near " << std::setprecision(1) << nearest_dist << " to " << nearest_p.type_str + std::to_string(nearest_idx);

        double angle = dot(pos, vel);
        std::ostringstream angle_value;
        angle_value << " ∠" << std::setprecision(1) << std::setw(8) << angle;
        append_lines(angle_value.str());
        std::ostringstream log_count;
        log_count << " n" << std::setw(4) << n_logs << "\n";
        append_lines(log_count.str());
        std::string cons_line_str = cons_line.str();
        std::string file_line_str = file_line.str();
        writePerParticleLog(cons_line_str, p);
        writeAllParticleLog(file_line_str);
        std::cout << cons_line.str() << std::flush;

        p.n_clamped = 0;
        p.max_energy = -100;
        p.min_energy = 100;
    }
    prev_highest_energy_idx = curr_highest_energy_idx;

    static int prev_detailed_logs = 0;
    static long prev_logged_step_count = 0;
    const auto now = std::chrono::steady_clock::now();
    double elapsed_seconds = std::chrono::duration<double>(now - ctx.start_time).count();
    long total_steps = ctx.n_time_steps.load();
    long delta_steps = total_steps - prev_logged_step_count;
    prev_logged_step_count = total_steps;

    std::ostringstream summary;
    summary << "   ke " << std::setprecision(1) << std::scientific << total_ke
            << "  pe " << total_pe << "  total e " << std::setprecision(2) << total_energy;
    summary << "   sim time: " << ctx.simulation_time
            << std::scientific << std::setprecision(2)
            << "  dt " << ctx.time_step_duration.load()
            << "  Elapsed " << std::fixed << std::setprecision(0) << elapsed_seconds << " s"
            << "   n" << std::setw(5) << n_logs;
    if (delta_steps > 1024)
        summary << "  stepsΔ " << (delta_steps / 1024) << "k ";
    else
        summary << "  stepsΔ " << delta_steps;
    summary << "  detailed logs " << (ctx.num_detailed_file_logs.load() - prev_detailed_logs);
    if (current_log_interval_ms != DEFAULT_LOG_INTERVAL_MS)
    {
        summary << "interval " << current_log_interval_ms << " ms";
    }
    prev_detailed_logs = ctx.num_detailed_file_logs.load();
    summary << "\n";

    std::string summary_text = summary.str();
    writeAllParticleLog(summary_text);
    std::cout << summary_text << std::flush;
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
            Vec3 pos = vload(p.pos);
            if (magnitude_sq(pos) > DONT_ESCAPE_RADIUS_SQ)
            {
                Vec3 vel = vload(p.vel);
                std::cout << "\tPARTICLE " << i << " EXCEEDED DON'T ESCAPE RADIUS. Setting velocity to zero.  Was: " << vel << "\n";
                vset_zero(p.vel);
                Vec3 clamped_pos = normalize(pos) * DONT_ESCAPE_RADIUS * 0.98;
                vstore(p.pos, clamped_pos);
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
              - In calcPairForces: accumulate B-field contributions into p.B_field
              - In calcEnergyForParticle: apply Lorentz force F = q(v × B_total)
    */

    double calcPairForces(Particle &p1, Particle &p2, SimulationContext &ctx)
    {
        Vec3 p1_pos = vload(p1.pos);
        Vec3 p2_pos = vload(p2.pos);
        Vec3 dist_vec = p2_pos - p1_pos;
        double dist_mag_sq = magnitude_sq(dist_vec);

        /*
            ELECTRIC FORCE (Coulomb force between instantaneous particle charges)
        */
        constexpr double FORCE_SOFTENING_FACTOR_SQ = 1e-26;
        double dist_mag_squared_safe = dist_mag_sq + FORCE_SOFTENING_FACTOR_SQ;
        double distance_mag = std::sqrt(dist_mag_squared_safe);
        Vec3 unit_dist_vec = dist_vec / distance_mag;

        double e_force_scalar = (K_COULOMB * p1.charge * p2.charge) / dist_mag_squared_safe;
        Vec3 e_force_vec = unit_dist_vec * e_force_scalar;

        // p1.e_force -= e_force_vec;
        vsub_eq(p1.e_force, e_force_vec);
        // p2.e_force += e_force_vec;
        vadd_eq(p2.e_force, e_force_vec);

        // Track force sources for visualization
        Vec3 force_on_p1 = e_force_vec * -1.0;
        Vec3 force_on_p2 = e_force_vec;
        // Force on p1 comes FROM p2
        if (p2.type == PROTON)
        {
            // p1.e_force_from_protons += force_on_p1;
            vadd_eq(p1.e_force_from_protons, force_on_p1);
        }
        else
        {
            // p1.e_force_from_elctrns += force_on_p1;
            vadd_eq(p1.e_force_from_elctrns, force_on_p1);
        }
        // Force on p2 comes FROM p1
        if (p1.type == PROTON)
        {
            // p2.e_force_from_protons += force_on_p2;
            vadd_eq(p2.e_force_from_protons, force_on_p2);
        }
        else
        {
            // p2.e_force_from_elctrns += force_on_p2;
            vadd_eq(p2.e_force_from_elctrns, force_on_p2);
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
        Vec3 p1_dipole_moment = vload(p1.magnet_dir) * p1.magnet_strength;
        Vec3 p2_dipole_moment = vload(p2.magnet_dir) * p2.magnet_strength;

        double p1_moment_dot_rhat = dot(p1_dipole_moment, unit_dist_vec);
        double p2_moment_dot_rhat = dot(p2_dipole_moment, unit_dist_vec);
        double mu1_dot_mu2 = dot(p1_dipole_moment, p2_dipole_moment);

        double softened_distance_to_the_fourth = dist_mag_squared_safe * dist_mag_squared_safe;
        double dipole_force_prefactor = (3.0 * K_MAGNETIC) / softened_distance_to_the_fourth;

        // Force components from dipole-dipole interaction (see Jackson EM, eq. 5.58)
        Vec3 dipole_component_1 = p2_dipole_moment * p1_moment_dot_rhat;
        Vec3 dipole_component_2 = p1_dipole_moment * p2_moment_dot_rhat;
        Vec3 dipole_component_3 = unit_dist_vec * mu1_dot_mu2;
        Vec3 dipole_component_4 = unit_dist_vec * (-5.0 * p1_moment_dot_rhat * p2_moment_dot_rhat);

        Vec3 net_dipole_components = dipole_component_1 + dipole_component_2 +
                                     dipole_component_3 + dipole_component_4;

        Vec3 dipole_dipole_force_on_p2 = net_dipole_components * dipole_force_prefactor;

        // p1.dipole_dipole_force -= dipole_dipole_force_on_p2;
        vsub_eq(p1.dipole_dipole_force, dipole_dipole_force_on_p2);
        // p2.dipole_dipole_force += dipole_dipole_force_on_p2;
        vadd_eq(p2.dipole_dipole_force, dipole_dipole_force_on_p2);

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
        double softened_distance_cubed = distance_mag * dist_mag_squared_safe;
        double inverse_softened_distance_cubed = 1.0 / softened_distance_cubed;

        // Force on p2's dipole from p1's moving charge B-field
        Vec3 p1_vel = vload(p1.vel);
        Vec3 mu2_cross_v1 = cross(p2_dipole_moment, p1_vel);
        double mu2_cross_v1_dot_rhat = dot(mu2_cross_v1, unit_dist_vec);
        double charge_field_coeff_p1 = K_MAGNETIC * p1.charge * inverse_softened_distance_cubed;
        Vec3 dipole_force_on_p2_from_p1_moving_charge = (mu2_cross_v1 - 3.0 * mu2_cross_v1_dot_rhat * unit_dist_vec) * charge_field_coeff_p1;

        // p2.dipole_with_moving_charge_forces += dipole_force_on_p2_from_p1_moving_charge;
        vadd_eq(p2.dipole_with_moving_charge_forces, dipole_force_on_p2_from_p1_moving_charge);
        // p1.dipole_with_moving_charge_forces -= dipole_force_on_p2_from_p1_moving_charge;
        vsub_eq(p1.dipole_with_moving_charge_forces, dipole_force_on_p2_from_p1_moving_charge);

        // Force on p1's dipole from p2's moving charge B-field
        Vec3 unit_vec_from_p2_to_p1 = -1.0 * unit_dist_vec;
        Vec3 p2_vel = vload(p2.vel);
        Vec3 mu1_cross_v2 = cross(p1_dipole_moment, p2_vel);
        double mu1_cross_v2_dot_rhat = dot(mu1_cross_v2, unit_vec_from_p2_to_p1);
        double charge_field_coeff_p2 = K_MAGNETIC * p2.charge * inverse_softened_distance_cubed;
        Vec3 dipole_force_on_p1_from_p2_moving_charge = (mu1_cross_v2 - 3.0 * mu1_cross_v2_dot_rhat * unit_vec_from_p2_to_p1) * charge_field_coeff_p2;

        // p1.dipole_with_moving_charge_forces += dipole_force_on_p1_from_p2_moving_charge;
        vadd_eq(p1.dipole_with_moving_charge_forces, dipole_force_on_p1_from_p2_moving_charge);
        // p2.dipole_with_moving_charge_forces -= dipole_force_on_p1_from_p2_moving_charge;
        vsub_eq(p2.dipole_with_moving_charge_forces, dipole_force_on_p1_from_p2_moving_charge);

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
        Vec3 B_biot_savart_from_p1_at_p2 = (K_MAGNETIC * p1.charge / dist_mag_squared_safe) *
                                           cross(p1_vel, unit_dist_vec);

        // Total B-field at p2 from p1 (both dipole and moving charge contributions)
        Vec3 B_total_from_p1_at_p2 = B_dipole_from_p1_at_p2 + B_biot_savart_from_p1_at_p2;
        // p2.B_field += B_total_from_p1_at_p2;
        vadd_eq(p2.B_field, B_total_from_p1_at_p2);

        // B-field at p1's location from p2's dipole
        Vec3 dipole_field_projection_from_p2 = 3.0 * p2_moment_dot_rhat * unit_vec_from_p2_to_p1;
        Vec3 B_dipole_from_p2_at_p1 = (K_MAGNETIC / softened_distance_cubed) *
                                      (dipole_field_projection_from_p2 - p2_dipole_moment);

        // B-field at p1's location from p2's moving charge (Biot-Savart)
        Vec3 B_biot_savart_from_p2_at_p1 = (K_MAGNETIC * p2.charge / dist_mag_squared_safe) *
                                           cross(p2_vel, unit_vec_from_p2_to_p1);

        // Total B-field at p1 from p2 (both dipole and moving charge contributions)
        Vec3 B_total_from_p2_at_p1 = B_dipole_from_p2_at_p1 + B_biot_savart_from_p2_at_p1;
        // p1.B_field += B_total_from_p2_at_p1;
        vadd_eq(p1.B_field, B_total_from_p2_at_p1);

        // Detailed logging (optional)
#if used
        if (ctx.log_magnet_details.load())
        {
            std::ostringstream detail;
            detail << "mag-detail pair "
                   << p1.type_str << p1.index << "↔" << p2.type_str << p2.index
                   << std::scientific << std::setprecision(2) << enable_plain_vec_format
                   << "\n  Distance: " << std::sqrt(dist_mag_squared_safe)
                   << "\n  μ₁: " << magnitude(p1_dipole_moment) << " ⮕" << p1_dipole_moment
                   << "\n  μ₂: " << magnitude(p2_dipole_moment) << " ⮕" << p2_dipole_moment
                   << "\n  [1] Dipole↔Dipole force on p2: " << magnitude(dipole_dipole_force_on_p2)
                   << " ⮕" << dipole_dipole_force_on_p2
                   << "\n  [2] Dipole-p2 ← Moving-charge-p1: " << magnitude(dipole_force_on_p2_from_p1_moving_charge)
                   << " ⮕" << dipole_force_on_p2_from_p1_moving_charge
                   << "\n  [2] Dipole-p1 ← Moving-charge-p2: " << magnitude(dipole_force_on_p1_from_p2_moving_charge)
                   << " ⮕" << dipole_force_on_p1_from_p2_moving_charge
                   << "\n  [3,4] B-field at p2 (dipole): " << magnitude(B_dipole_from_p1_at_p2)
                   << " ⮕" << B_dipole_from_p1_at_p2
                   << "\n  [3,4] B-field at p2 (Biot-Savart): " << magnitude(B_biot_savart_from_p1_at_p2)
                   << " ⮕" << B_biot_savart_from_p1_at_p2
                   << "\n  [3,4] B-field at p2 (total): " << magnitude(B_total_from_p1_at_p2)
                   << " ⮕" << B_total_from_p1_at_p2
                   << "\n  steps: " << ctx.n_time_steps.load() << "\n";
            writePhysicsDetailedLog(detail.str());
        }
#endif
        return dist_mag_sq;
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

        Vec3 p_vel = vload(p.vel);
        Vec3 p_B_field = vload(p.B_field);
        Vec3 lorentz_force = p.charge * cross(p_vel, p_B_field);
        vstore(p.lorentz_force, lorentz_force);

        // Total force from electric and magnetic sources
        Vec3 p_e_force = vload(p.e_force);
        Vec3 p_dipole_dipole_force = vload(p.dipole_dipole_force);
        Vec3 p_dipole_with_moving_charge_forces = vload(p.dipole_with_moving_charge_forces);
        Vec3 total_force = p_e_force + p_dipole_dipole_force + p_dipole_with_moving_charge_forces + lorentz_force;
        vstore(p.total_force, total_force);

        // Save for logging
        vstore(p.electric_force_log, vload(p.e_force));
        vstore(p.dipole_with_moving_charge_forces_log, vload(p.dipole_with_moving_charge_forces));
        vstore(p.dipole_dipole_force_log, vload(p.dipole_dipole_force));
        vstore(p.lorentz_force_log, lorentz_force);
        vstore(p.B_field_log, vload(p.B_field));

#if used
        // Dipole force anomaly detection
        double dipole_forces_magnitude = magnitude(p.dipole_with_moving_charge_forces_log);
        double dipole_force_mag = magnitude(p.dipole_dipole_force_log);
        if (dipole_force_mag > 0.0 && dipole_forces_magnitude > 0)
        {
            double ratio = dipole_force_mag / dipole_forces_magnitude;
            constexpr double DIPOLE_FORCE_ANOMALY_RATIO = 10.0;
            if (ratio > DIPOLE_FORCE_ANOMALY_RATIO)
            {
                ctx.num_detailed_file_logs += 1;
                std::ostringstream oss;
                oss << "dipole-force-anomaly\n"
                    << (p.type == ELECTRON ? "E" : "P") << p.index << std::scientific << std::setprecision(1)
                    << " dipole_dipole_force " << dipole_force_mag << " ⮕" << p.dipole_dipole_force_log
                    << "\n dipole_with_moving_charge_forces (total) " << dipole_forces_magnitude << " ⮕" << p.dipole_with_moving_charge_forces_log
                    << "\n moving_charge_force " << magnitude(p.moving_charge_force_log) << " ⮕" << p.moving_charge_force_log
                    << "\n lorentz_force " << magnitude(lorentz_force) << " ⮕" << lorentz_force
                    << "\n ratio " << ratio
                    << "\n sim_time " << ctx.simulation_time
                    << " steps " << ctx.n_time_steps.load() << "\n";
                std::cout << oss.str();
                triggerDebuggerBreak();
            }
        }
#endif

#if !CALCULATE_MAGNET_DIR_IN_RENDER_THREAD
        // Update magnetic dipole direction to align with local B-field
        constexpr double MAGNET_DIR_MIN_FIELD_SQ = 1e-28;
        constexpr double MAGNET_DIR_SMOOTH_ALPHA = 0.15;
        constexpr double MAGNET_DIR_MIN_BLEND_NORM_SQ = 1e-30;

        double B_field_mag_sq = magnitude_sq(p_B_field);
        if (B_field_mag_sq > MAGNET_DIR_MIN_FIELD_SQ)
        {
            Vec3 desired_dir = normalize(p_B_field);
            Vec3 current_magnet_dir = vload(p.magnet_dir);
            Vec3 blended_dir = current_magnet_dir * (1.0 - MAGNET_DIR_SMOOTH_ALPHA) +
                               desired_dir * MAGNET_DIR_SMOOTH_ALPHA;
            double blended_mag_sq = magnitude_sq(blended_dir);
            if (blended_mag_sq > MAGNET_DIR_MIN_BLEND_NORM_SQ)
            {
                // p.magnet_dir = normalize(blended_dir);
                vstore(p.magnet_dir, normalize(blended_dir));
            }
            else
            {
                // p.magnet_dir = desired_dir;
                vstore(p.magnet_dir, desired_dir);
            }
        }
#endif

        // Update visualization force components
        // p.e_f_from_elctrns_for_vis = p.e_force_from_elctrns;
        vstore(p.e_f_from_elctrns_for_vis, vload(p.e_force_from_elctrns));
        // p.e_f_from_protons_for_vis = p.e_force_from_protons;
        vstore(p.e_f_from_protons_for_vis, vload(p.e_force_from_protons));

        // Integrate motion: F = ma → a = F/m
        // Vec3 total_force = vload(p.total_force);  // Already declared above
        Vec3 accel = total_force / p.mass;
        // Vec3 p_vel = vload(p.vel);  // Already declared above
        p_vel = p_vel + accel * dt;
        vstore(p.vel, p_vel);
        Vec3 p_pos = vload(p.pos);
        p_pos = p_pos + p_vel * dt;
        vstore(p.pos, p_pos);

        // Energy calculations and clamping
        double ke = 0.5 * p.mass * magnitude_sq(p_vel);
        double total_energy = ke;
        double pe = 0;

        if (p.type == ELECTRON)
        {
            // double r = magnitude(p.pos);
            double r = magnitude(p_pos);
            if (r > R0_POTENTIAL_WELL)
            {
                pe = (K_COULOMB * E_CHARGE * ctx.sum_of_proton_charges) *
                     (1.0 / R0_POTENTIAL_WELL - 1.0 / r);
                total_energy += pe;

                // Energy clamping to prevent escape
                Vec3 p_pos = vload(p.pos);
                Vec3 p_vel = vload(p.vel);
                if (dot(p_pos, p_vel) > 0.0)
                {
                    if (total_energy > CLAMP_TOTAL_ENERGY)
                    {
                        Vec3 old_vel = p_vel;
                        vstore(p.vel, p_vel * 0.9);
                        p.clamped = true;
                        p.n_clamped += 1;
                        logEnergyClamp(ctx, p, total_energy, ke, pe, old_vel);
                    }
                }
            }
        }

        if (total_energy > p.max_energy)
            p.max_energy = total_energy;
        if (total_energy < p.min_energy)
            p.min_energy = total_energy;
    }

} // namespace

void physics_calc_thread(SimulationContext *ctx)
{
    ctx->simulation_time = 0.0;

    std::cout << "\n=== PHYSICS THREAD STARTING ===" << std::endl;
    std::cout << "use_parallel_force_calc = " << ctx->use_parallel_force_calc.load() << std::endl;
    std::cout << "Number of particles = " << ctx->particles.size() << std::endl;

    // Initialize thread pool if parallel mode is enabled
    std::unique_ptr<ThreadPool> thread_pool;

    if (ctx->use_parallel_force_calc.load())
    {
        // Thread pool size = number of hardware threads - 1
        // (reserve one for the main/render thread)
        size_t num_threads = std::max(1u, std::thread::hardware_concurrency() - 1);
        thread_pool = std::make_unique<ThreadPool>(num_threads);

        std::cout << ">>> PARALLEL MODE ENABLED <<<" << std::endl;
        std::cout << "Thread pool initialized with " << num_threads
                  << " threads for " << ctx->particles.size() << " particles" << std::endl;
    }
    else
    {
        std::cout << ">>> SERIAL MODE (no parallelization) <<<" << std::endl;
    }
    std::cout << "=== PHYSICS THREAD RUNNING ===" << std::endl
              << std::endl;

    while (ctx->run_physics_calc_thread)
    {
        double current_phase = 0.0;
        double dt = ctx->time_step_duration.load();
        double sim_time = ctx->simulation_time;

        for (auto &p : ctx->particles)
        {
            vset_zero(p.e_force);
            vset_zero(p.dipole_with_moving_charge_forces);
            vset_zero(p.e_force_from_elctrns);
            vset_zero(p.e_force_from_protons);
            vset_zero(p.B_field);
            vset_zero(p.dipole_dipole_force);
            current_phase = 2.0 * PI * p.frequency * sim_time + p.phase_offset;
            p.charge = p.base_charge * (1.0 + cos(current_phase));
            p.magnet_strength = p.base_magnet * (1.0 + cos(current_phase + PI));
        }

        double min_dist_sq_this_step = std::numeric_limits<double>::max();

        // Force calculation: use parallel or serial depending on flag
        if (ctx->use_parallel_force_calc.load() && thread_pool)
        {
            // PARALLEL VERSION - particle-level parallelization with better load balancing
            const size_t num_particles = ctx->particles.size();
            const size_t num_threads = thread_pool->size();

            // Use atomic counter for dynamic work distribution (better load balancing)
            std::atomic<size_t> next_particle{0};

            // Launch worker threads
            for (size_t thread_id = 0; thread_id < num_threads; ++thread_id)
            {
                thread_pool->enqueue([ctx, num_particles, &next_particle]()
                {
                    // Each thread grabs the next available particle dynamically
                    while (true)
                    {
                        size_t i = next_particle.fetch_add(1, std::memory_order_relaxed);
                        if (i >= num_particles)
                            break;

                        auto& p1 = ctx->particles[i];

                        // Calculate forces with all particles after this one
                        for (size_t j = i + 1; j < num_particles; ++j)
                        {
                            auto& p2 = ctx->particles[j];
                            calcPairForces(p1, p2, *ctx);
                        }
                    }
                });
            }

            // Wait for all threads to complete
            thread_pool->wait();

            // Calculate min distance serially (fast, happens once per timestep)
            for (size_t i = 0; i < num_particles; ++i)
            {
                Vec3 p1_pos = vload(ctx->particles[i].pos);
                for (size_t j = i + 1; j < num_particles; ++j)
                {
                    Vec3 p2_pos = vload(ctx->particles[j].pos);
                    double dist_sq = magnitude_sq(p2_pos - p1_pos);
                    if (dist_sq < min_dist_sq_this_step)
                    {
                        min_dist_sq_this_step = dist_sq;
                    }
                }
            }
        }
        else
        {
            // SERIAL VERSION (original code)
            for (size_t i = 0; i < ctx->particles.size(); ++i)
            {
                for (size_t j = i + 1; j < ctx->particles.size(); ++j)
                {
                    auto &p2 = ctx->particles[j];
                    auto &p1 = ctx->particles[i];
                    double dist_mag_sq = calcPairForces(p1, p2, *ctx);
                    if (dist_mag_sq < min_dist_sq_this_step)
                    {
                        min_dist_sq_this_step = dist_mag_sq;
                    }
                }
            }
        }

        // Used when we want extra logging if particles are close
        ctx->min_particle_dist_sq = min_dist_sq_this_step;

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
        // cout << " t" << ctx->n_time_steps << " ";
    }
}
