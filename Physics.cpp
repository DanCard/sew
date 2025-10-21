#include "Physics.h"
#include "Constants.h"
#include "Vector.h"

#include <algorithm>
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
        oss << "periodic-" << std::put_time(tm_ptr, "%Y%m%d-%H%M%S") << ".log";
        std::filesystem::path log_path = std::filesystem::path(PHYSICS_LOG_DIR) / oss.str();
        return log_path.string();
    }

    std::ofstream &intervalLogStream()
    {
        static const std::string log_filename = makePhysicsLogFilename();
        static std::ofstream log_file("interval-" + log_filename, std::ios::out | std::ios::trunc);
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
        ctx.num_detailed_file_logs += 1; // For logging / debug.  Exit after 10K invocations to avoid filling up disk.
        std::ostringstream oss;
        oss << "clamp "
            << (p.type == ELECTRON ? "E" : "P") << p.index
            << std::scientific << std::setprecision(2)
            << " totalE " << total_energy_before_clamp
            << " KE " << kinetic_energy
            << " PE " << potential_energy
            << " limit " << CLAMP_TOTAL_ENERGY
            << " dot(r,v_old) " << dot(p.pos, old_vel)
            << " v old " << magnitude(old_vel) << " →" << old_vel
            << " v new " << magnitude(p.vel) << " →" << p.vel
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
        float charge_percent = (p.charge / E_CHARGE) * 100.0f;
        auto append_lines = [&](std::string append_text)
        {
            file_line << append_text;
            cons_line << append_text;
        };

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

        double total_force_mag = append_force_entry("tot", p.total_force);

        // log the angle of a force.
        if (total_force_mag > 1e-24)
        {
            constexpr double RAD_TO_DEG = 180.0 / PI;
            double xy_plane_mag = std::hypot(p.total_force[0], p.total_force[1]);
            double azimuth_deg = std::atan2(p.total_force[1], p.total_force[0]) * RAD_TO_DEG;
            double elevation_deg = std::atan2(p.total_force[2], xy_plane_mag) * RAD_TO_DEG;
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
            append_force_entry("elF", p.electric_force_log);
        }

        if (ctx.log_magnet_details.load())
        {
            append_force_entry("dipo", p.dipole_dipole_force_log);
            append_force_entry("dimo", p.dipole_with_moving_charge_forces_log);
            append_force_entry("move", p.lorentz_force_log);
        }

        double vel_mag = magnitude(p.vel);
        double pos_mag = magnitude(p.pos);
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
                p.vel = p.vel * 0.9;
                p.clamped = true;
            }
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
            double dist_sq = magnitude_sq(p.pos - ctx.particles[j].pos);
            if (dist_sq < min_dist_sq)
            {
                min_dist_sq = dist_sq;
                nearest_idx = j;
            }
        }
        double nearest_dist = std::sqrt(min_dist_sq);
        const auto &nearest_p = ctx.particles[nearest_idx];
        file_line << " Near " << std::setprecision(1) << nearest_dist << " to " << nearest_p.type_str + std::to_string(nearest_idx);

        auto angle = dot(p.pos, p.vel);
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
        p.prev_dipole_forces_for_log = p.dipole_with_moving_charge_forces_log;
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
    summary << "\t ke " << std::setprecision(1) << std::scientific << total_ke
            << "  pe " << total_pe << "  total e " << std::setprecision(2) << total_energy;
    summary << "\t sim time: " << ctx.simulation_time
            << std::scientific << std::setprecision(2)
            << "  dt " << ctx.time_step_duration.load()
            << "  Elapsed " << std::fixed << std::setprecision(0) << elapsed_seconds << " s\t"
            << " n" << std::setw(5) << n_logs
            << "  stepsΔ " << (delta_steps / 1024) << "k "
            << "  detailed logs " << (ctx.num_detailed_file_logs - prev_detailed_logs);
    if (current_log_interval_ms != DEFAULT_LOG_INTERVAL_MS)
    {
        summary << "interval " << current_log_interval_ms << " ms";
    }
    summary << "\n";
    prev_detailed_logs = ctx.num_detailed_file_logs;

    std::string summary_text = summary.str();
    writeAllParticleLog(summary_text);
    std::cout << summary_text << std::flush;
}

namespace
{
    constexpr double BOHR_RADIUS = 5.29177210903e-11;      // meters
    constexpr double DONT_ESCAPE_RADIUS = BOHR_RADIUS / 4; // A cheat for digital errors of gaining energy.
    constexpr double DONT_ESCAPE_RADIUS_SQ = DONT_ESCAPE_RADIUS * DONT_ESCAPE_RADIUS;

    // #if !USE_REFACTORED_MAGNETIC_FORCES
    double calcPairForces(Particle &p1, Particle &p2, SimulationContext &ctx)
    {
        Vec3 dist_vec = p2.pos - p1.pos;
        double dist_mag_sq = magnitude_sq(dist_vec);

        /*
            1) Coulomb force between instantaneous particle charges.
        */
        constexpr double FORCE_SOFTENING_FACTOR_SQ = 1e-26;
        double dist_mag_squared_safe = dist_mag_sq + FORCE_SOFTENING_FACTOR_SQ;
        double e_force_scalar = (K_COULOMB * p1.charge * p2.charge) / dist_mag_squared_safe;
        double distance_mag = std::sqrt(dist_mag_squared_safe);
        Vec3 unit_dist_vec = dist_vec / distance_mag;
        Vec3 e_force_vec = unit_dist_vec * e_force_scalar;
        p1.e_force = p1.e_force - e_force_vec;
        p2.e_force = p2.e_force + e_force_vec;

        Vec3 force_on_p1 = e_force_vec * -1.0;
        Vec3 force_on_p2 = e_force_vec;
        // Force on p1 comes FROM p2
        if (p2.type == PROTON)
        {
            p1.e_force_from_protons += force_on_p1; // Only used for visualization / debug.
        }
        else
        {
            p1.e_force_from_elctrns += force_on_p1; // Only used for visualization / debug.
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
            -------------------------------------------------------------------------
            2) Magnetic dipole–dipole interaction between intrinsic magnetic moments.
            -------------------------------------------------------------------------
        */
        // Magnetic dipole moment vectors for each particle (μ = direction × strength). These represent
        // the intrinsic magnetic orientations that drive dipole–dipole coupling.
        Vec3 p1_dipole_moment = p1.magnet_dir * p1.magnet_strength;
        Vec3 p2_dipole_moment = p2.magnet_dir * p2.magnet_strength;

        // Project each dipole moment onto the line connecting the particles so we can decompose the
        // interaction into parallel and perpendicular components.
        double p1_moment_projection_onto_r_hat = dot(p1_dipole_moment, unit_dist_vec);
        double p2_moment_projection_onto_r_hat = dot(p2_dipole_moment, unit_dist_vec);
        double mutual_dipole_dot_product = dot(p1_dipole_moment, p2_dipole_moment);

        // The classical dipole–dipole force scales as 1 / r⁴.  Use the softened squared distance to keep
        // the derivative continuous near r → 0 and avoid numerical blow-ups during close encounters.
        double softened_distance_to_the_fourth = dist_mag_squared_safe * dist_mag_squared_safe;
        double dipole_force_scalar_multiplier = (3.0 * K_MAGNETIC) / softened_distance_to_the_fourth;

        // Break the analytic expression for the dipole force into well-named pieces so the algebra is
        // easier to verify.  See, e.g., Jackson (3rd ed.) eq. 5.58 for the full derivation.
        Vec3 dipole_force_component_from_p2_moment = p2_dipole_moment * p1_moment_projection_onto_r_hat;
        Vec3 dipole_force_component_from_p1_moment = p1_dipole_moment * p2_moment_projection_onto_r_hat;
        Vec3 dipole_force_component_from_mutual_alignment = unit_dist_vec * mutual_dipole_dot_product;
        Vec3 dipole_force_component_from_parallel_cancellation =
            unit_dist_vec *
            (-5.0 * p1_moment_projection_onto_r_hat * p2_moment_projection_onto_r_hat);
        Vec3 net_dipole_force_components =
            dipole_force_component_from_p2_moment + dipole_force_component_from_p1_moment +
            dipole_force_component_from_mutual_alignment + dipole_force_component_from_parallel_cancellation;

        Vec3 dipole_force_on_p2 = net_dipole_force_components * dipole_force_scalar_multiplier;
        p1.dipole_dipole_force -= dipole_force_on_p2;
        p2.dipole_dipole_force += dipole_force_on_p2;

        /*
            3) Force on each dipole due to the magnetic field generated by the partner's moving charge.

            https://en.wikipedia.org/wiki/Biot%E2%80%93Savart_law#Point_charge_at_constant_vel
        */
        double softened_distance_cubed = distance_mag * dist_mag_squared_safe;
        double inverse_softened_distance_cubed = 1.0 / softened_distance_cubed;

        // Lorentz force contribution on particle 2 coming from particle 1's moving charge.  The term
        // μ₂ × v₁ estimates the magnetic field generated by particle 1 as seen by particle 2.
        Vec3 p2_dipole_cross_p1_vel = cross(p2_dipole_moment, p1.vel);
        double p2_dipole_cross_vel_projection = dot(p2_dipole_cross_p1_vel, unit_dist_vec);
        double charge_field_strength_from_p1 = K_MAGNETIC * p1.charge * inverse_softened_distance_cubed;
        Vec3 charge_force_on_p2_from_p1_charge = (p2_dipole_cross_p1_vel - 3.0 * p2_dipole_cross_vel_projection * unit_dist_vec) * charge_field_strength_from_p1;
        p2.dipole_with_moving_charge_forces += charge_force_on_p2_from_p1_charge;
        p1.dipole_with_moving_charge_forces -= charge_force_on_p2_from_p1_charge;

        // Repeat the same logic for the reciprocal force on particle 1 due to particle 2's velocity.
        Vec3 unit_vec_from_p2_to_p1 = -1.0 * unit_dist_vec;
        Vec3 p1_dipole_cross_p2_vel = cross(p1_dipole_moment, p2.vel);
        double p1_dipole_cross_vel_projection =
            dot(p1_dipole_cross_p2_vel, unit_vec_from_p2_to_p1);
        double charge_field_strength_from_p2 = K_MAGNETIC * p2.charge * inverse_softened_distance_cubed;
        Vec3 charge_force_on_p1_from_p2_charge = (p1_dipole_cross_p2_vel - 3.0 * p1_dipole_cross_vel_projection * unit_vec_from_p2_to_p1) * charge_field_strength_from_p2;
        p1.dipole_with_moving_charge_forces += charge_force_on_p1_from_p2_charge;
        p2.dipole_with_moving_charge_forces -= charge_force_on_p1_from_p2_charge;

        {
            double dipole_force_on_p2_magnitude = magnitude(dipole_force_on_p2);
            double pair_force_ratio = abs(dipole_force_on_p2_magnitude / magnitude(p1.dipole_with_moving_charge_forces));
            std::ostringstream detail;
            detail << "mag-detail pair "
                   << p1.type_str << p1.index << "↔" << p2.type_str << p2.index
                   << std::scientific << std::setprecision(2) << enable_plain_vec_format
                   << "\t dist_mag_squared_safe " << std::sqrt(dist_mag_squared_safe)
                   << "\t ratio(dipole/move) " << pair_force_ratio
                   << "\n \t r̂ " << unit_dist_vec
                   << "\t μ1 " << magnitude(p1_dipole_moment) << " ⮕" << p1_dipole_moment
                   << "\t μ2 " << magnitude(p2_dipole_moment) << " ⮕" << p2_dipole_moment
                   << "\n\tcomponents c1 " << magnitude(dipole_force_component_from_p2_moment) << " ⮕" << dipole_force_component_from_p2_moment
                   << "   c2 " << magnitude(dipole_force_component_from_p1_moment) << " ⮕" << dipole_force_component_from_p1_moment
                   << "   c3 " << magnitude(dipole_force_component_from_mutual_alignment) << " ⮕" << dipole_force_component_from_mutual_alignment
                   << "   c4 " << magnitude(dipole_force_component_from_parallel_cancellation) << " ⮕" << dipole_force_component_from_parallel_cancellation
                   << "\n  net_dipole_force_components " << magnitude(net_dipole_force_components) << " ⮕" << net_dipole_force_components
                   << "\t dipole_force_scalar_multiplier " << dipole_force_scalar_multiplier
                   << "\n  dipole_force_on_p2 " << magnitude(dipole_force_on_p2) << " ⮕" << dipole_force_on_p2
                   << "\n\t\t steps " << ctx.n_time_steps.load()
                   << "\n";
            auto out_str = detail.str();
            writePhysicsDetailedLog(out_str);
            // std::cout << out_str << std::flush;
        }

        /*
            We’ve already worked out how the two particles push on each other.
            Now we also care about the magnetic field that particle 1 creates right where
            particle 2 is at (and vice‑versa).

            1. Lorentz force on the charge – The Lorentz term is q (v × B). To evaluate it for particle 2,
               we must know the total magnetic field (B) at particle 2 that comes from particle 1.
               That field has two parts:

                a. the dipole field from particle 1’s intrinsic magnetic moment (B_dipole_from_p1)

                b. the field created by particle 1’s moving charge (Biot–Savart term, biot_savart_p1).
                    We add those together (B_field_from_p1_at_p2) and accumulate them into p2.B_field.
                    After every pair is processed, p.B_field holds the superposition of all other
                    particles’ contributions at that location, so calcEnergyForParticle can do
                    p.charge * cross(p.vel, p.B_field).

            2. Aligning the intrinsic dipole – Later, when we want the particle’s magnetic moment
                to point along the local field (either in the physics thread or the render thread),
                we need that same total field.
                We snapshot it into p.B_field_log and use it in the magnet-direction update
                (Physics.cpp:calcEnergyForParticle() or Rendering.cpp:146-164).
                Without accumulating the dipole and charge-induced pieces, we’d steer the moment using
                only part of the real field.

        4) Accumulate magnetic field contributions (dipole + moving charge) for Lorentz force & dipole
                alignment.

            For each particle pair we already computed both parts of the magnetic field that
            particle 1 creates at particle 2’s location: the dipole field (B_dipole_from_p1) and the
            field from its moving charge via Biot–Savart (biot_savart_p1).
            We add their sum to p2.B_field, then use that full field to:

                - Provide the render/physics threads with the actual local B so the
                  intrinsic magnetic moment can align with it later
                  (p.B_field_log and the render thread aligns toward it in Rendering.cpp).

            Build the total magnetic field at each particle, combining dipole and moving-charge components,
            and that this total drives both the Lorentz forces and the dipole orientation logic.
        */
        Vec3 dipole_field_projection_from_p1 = 3.0 * p1_moment_projection_onto_r_hat * unit_dist_vec;
        Vec3 dipole_B_field_from_p1 = (K_MAGNETIC / softened_distance_cubed) *
                                      (dipole_field_projection_from_p1 - p1_dipole_moment);
        Vec3 biot_savart_field_from_p1 = (K_MAGNETIC * p1.charge / dist_mag_squared_safe) * cross(p1.vel, unit_dist_vec);
        Vec3 total_mag_field_from_p1_at_p2 = dipole_B_field_from_p1 + biot_savart_field_from_p1;
        p2.B_field += total_mag_field_from_p1_at_p2;

        Vec3 dipole_field_projection_from_p2 = 3.0 * p2_moment_projection_onto_r_hat * unit_vec_from_p2_to_p1;
        Vec3 dipole_B_field_from_p2 = (K_MAGNETIC / softened_distance_cubed) *
                                      (dipole_field_projection_from_p2 - p2_dipole_moment);
        Vec3 biot_savart_field_from_p2 = (K_MAGNETIC * p2.charge / dist_mag_squared_safe) * cross(p2.vel, unit_vec_from_p2_to_p1);
        Vec3 total_B_field_from_p2_at_p1 = dipole_B_field_from_p2 + biot_savart_field_from_p2;
        p1.B_field += total_B_field_from_p2_at_p1;

#if used
        {
            double dipole_force_on_p2_magnitude = magnitude(dipole_force_on_p2);
            double pair_force_ratio = abs(dipole_force_on_p2_magnitude / magnitude(p1.dipole_with_moving_charge_forces));
            std::ostringstream detail;
            detail << "mag-detail pair "
                   << (p1.type == ELECTRON ? "E" : "P") << p1.index
                   << "↔"
                   << (p2.type == ELECTRON ? "E" : "P") << p2.index
                   << std::scientific << std::setprecision(3) << enable_plain_vec_format
                   << "\t dist_mag_squared_safe " << std::sqrt(dist_mag_squared_safe)
                   << "\t ratio(dipole/move) " << pair_force_ratio
                   << "\n \t r̂ " << unit_dist_vec
                   << "\t μ1 " << magnitude(p1_dipole_moment) << " ⮕" << p1_dipole_moment
                   << "\t μ2 " << magnitude(p2_dipole_moment) << " ⮕" << p2_dipole_moment
                   << "\n\tcomponents c1 " << magnitude(dipole_force_component_from_p2_moment) << " ⮕" << dipole_force_component_from_p2_moment
                   << "   c2 " << magnitude(dipole_force_component_from_p1_moment) << " ⮕" << dipole_force_component_from_p1_moment
                   << "   c3 " << magnitude(dipole_force_component_from_mutual_alignment) << " ⮕" << dipole_force_component_from_mutual_alignment
                   << "   c4 " << magnitude(dipole_force_component_from_parallel_cancellation) << " ⮕" << dipole_force_component_from_parallel_cancellation
                   << "\n  net_dipole_force_components " << magnitude(net_dipole_force_components) << " ⮕" << net_dipole_force_components
                   << "\t dipole_force_scalar_multiplier " << dipole_force_scalar_multiplier
                   << "\n  dipole_force_on_p2 " << magnitude(dipole_force_on_p2) << " ⮕" << dipole_force_on_p2
                   << "\n  dipole_B_field_from_p1 " << magnitude(dipole_B_field_from_p1) << " ⮕" << dipole_B_field_from_p1
                   << "   biot_savart_field_from_p1 " << magnitude(biot_savart_field_from_p1) << " ⮕" << biot_savart_field_from_p1
                   << "   total_mag_field_from_p1_at_p2 " << magnitude(total_mag_field_from_p1_at_p2) << " ⮕" << total_mag_field_from_p1_at_p2
                   << "\n  dipole_B_field_from_p2 " << magnitude(dipole_B_field_from_p2) << " ⮕" << dipole_B_field_from_p2
                   << "   biot_savart_field_from_p2 " << magnitude(biot_savart_field_from_p2) << " ⮕" << biot_savart_field_from_p2
                   << "   total_B_field_from_p2_at_p1 " << magnitude(total_B_field_from_p2_at_p1) << " ⮕" << total_B_field_from_p2_at_p1
                   << "\n\t\t steps " << ctx.n_time_steps.load()
                   << "\n";
            auto out_str = detail.str();
            writePhysicsDetailedLog(out_str);
            // std::cout << out_str << std::flush;
        }
#endif
        return dist_mag_sq;
    }

    // Also calc magnetic dipole direction
    void calcEnergyForParticle(Particle &p, SimulationContext &ctx, double dt)
    {
        p.total_force = p.e_force + p.dipole_with_moving_charge_forces;
        p.electric_force_log = p.e_force;
        p.dipole_with_moving_charge_forces_log = p.dipole_with_moving_charge_forces;
        p.dipole_dipole_force_log = p.dipole_dipole_force;

        p.B_field_log = p.B_field;

        // Why is dipole force so large?
        {
            double dipole_forces_magnitude = magnitude(p.dipole_with_moving_charge_forces_log);
            double dipole_force_mag = magnitude(p.dipole_dipole_force_log);
            if (dipole_force_mag > 0.0 && dipole_forces_magnitude > 0)
            {
                double ratio = dipole_force_mag / dipole_forces_magnitude;
                constexpr double DIPOLE_FORCE_ANOMALY_RATIO = 10.0;
                if (ratio > DIPOLE_FORCE_ANOMALY_RATIO)
                {
                    //                     logDipoleForceAnomaly(ctx, p, mag_force_mag, dipole_force_mag, ratio);
                    {
                        ctx.num_detailed_file_logs += 1;
                        std::ostringstream oss;
                        oss << "dipole-force-anomaly\n"
                            << (p.type == ELECTRON ? "E" : "P") << p.index << std::scientific << std::setprecision(1)
                            << " p.dipole_dipole_force_log " << magnitude(p.dipole_dipole_force_log) << " ⮕" << p.dipole_dipole_force_log
                            << " dipole_forces_magnitude (total) " << dipole_forces_magnitude
                            << " p.dipole_with_moving_charge_forces_log " << p.dipole_with_moving_charge_forces_log
                            << " ratio " << ratio
                            << " p.moving_charge_force_log " << magnitude(p.lorentz_force_log) << "\n"
                            << " sim_time " << ctx.simulation_time
                            << " steps " << ctx.n_time_steps.load()
                            << "\n";
                        std::cout << oss.str();
                    }

                    triggerDebuggerBreak();
                }
            }
        }

#if !CALCULATE_MAGNET_DIR_IN_RENDER_THREAD
        constexpr double MAGNET_DIR_MIN_FIELD_SQ = 1e-28;      // Ignore tiny fields to avoid noise
        constexpr double MAGNET_DIR_SMOOTH_ALPHA = 0.15;       // Blend factor steering dipole axis toward magnetic field
        constexpr double MAGNET_DIR_MIN_BLEND_NORM_SQ = 1e-30; // Guard against normalization of near-zero vectors

        double B_field_mag_sq = magnitude_sq(p.B_field);
        if (B_field_mag_sq > MAGNET_DIR_MIN_FIELD_SQ)
        {
            double inv_mag = 1.0 / std::sqrt(B_field_mag_sq);
            Vec3 desired_dir = p.B_field * inv_mag;
            Vec3 blended_dir = p.magnet_dir * (1.0 - MAGNET_DIR_SMOOTH_ALPHA) + desired_dir * MAGNET_DIR_SMOOTH_ALPHA;
            double blended_mag_sq = magnitude_sq(blended_dir);
            if (blended_mag_sq > MAGNET_DIR_MIN_BLEND_NORM_SQ)
            {
                double inv_blended_mag = 1.0 / std::sqrt(blended_mag_sq);
                p.magnet_dir = blended_dir * inv_blended_mag;
            }
            else
            {
                p.magnet_dir = desired_dir;
            }
        }
#endif
        Vec3 lorentz_force = p.charge * cross(p.vel, p.B_field);
        p.total_force += lorentz_force;
        p.e_f_from_elctrns_for_vis = p.e_force_from_elctrns;
        p.e_f_from_protons_for_vis = p.e_force_from_protons;
        Vec3 accel = p.total_force / p.mass;
        p.vel = p.vel + accel * dt;
        p.pos = p.pos + p.vel * dt;
        double ke = 0.5 * p.mass * magnitude_sq(p.vel); // Kinetic Energy
        double total_energy = ke;
        double pe = 0;
        if (p.type == ELECTRON)
        {
            double r = magnitude(p.pos);
            if (r > R0_POTENTIAL_WELL)
            {
                pe = (K_COULOMB * E_CHARGE * ctx.sum_of_proton_charges) *
                     (1 / R0_POTENTIAL_WELL - 1 / r);
                total_energy += pe;

                if (dot(p.pos, p.vel) > 0.0)
                {
                    if (total_energy > CLAMP_TOTAL_ENERGY)
                    {
                        Vec3 old_vel = p.vel;
                        Vec3 vel_unit_vec = normalize(old_vel);
                        double vel_scale_clamp = CLAMP_TOTAL_ENERGY / total_energy;
                        p.vel = vel_unit_vec * vel_scale_clamp;
                        p.clamped = true;
                        p.n_clamped += 1;
                        logEnergyClamp(ctx,
                                       p,
                                       total_energy,
                                       ke,
                                       pe,
                                       old_vel);
                    }
                }
            }
        }
        if (total_energy > p.max_energy)
            p.max_energy = total_energy;
        if (total_energy < p.min_energy)
            p.min_energy = total_energy;
    }
    // #endif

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
              - In calcPairForces_refactored: accumulate B-field contributions into p.B_field
              - In calcEnergyForParticle_refactored: apply Lorentz force F = q(v × B_total)
    */

    double calcPairForces_refactored(Particle &p1, Particle &p2, SimulationContext &ctx)
    {
        Vec3 dist_vec = p2.pos - p1.pos;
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

        p1.e_force = p1.e_force - e_force_vec;
        p2.e_force = p2.e_force + e_force_vec;

        // Track force sources for visualization
        Vec3 force_on_p1 = e_force_vec * -1.0;
        Vec3 force_on_p2 = e_force_vec;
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

        p1.dipole_dipole_force -= dipole_dipole_force_on_p2;
        p2.dipole_dipole_force += dipole_dipole_force_on_p2;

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
        Vec3 mu2_cross_v1 = cross(p2_dipole_moment, p1.vel);
        double mu2_cross_v1_dot_rhat = dot(mu2_cross_v1, unit_dist_vec);
        double charge_field_coeff_p1 = K_MAGNETIC * p1.charge * inverse_softened_distance_cubed;
        Vec3 dipole_force_on_p2_from_p1_moving_charge =
            (mu2_cross_v1 - 3.0 * mu2_cross_v1_dot_rhat * unit_dist_vec) * charge_field_coeff_p1;

        p2.dipole_with_moving_charge_forces += dipole_force_on_p2_from_p1_moving_charge;
        p1.dipole_with_moving_charge_forces -= dipole_force_on_p2_from_p1_moving_charge;

        // Force on p1's dipole from p2's moving charge B-field
        Vec3 unit_vec_from_p2_to_p1 = -1.0 * unit_dist_vec;
        Vec3 mu1_cross_v2 = cross(p1_dipole_moment, p2.vel);
        double mu1_cross_v2_dot_rhat = dot(mu1_cross_v2, unit_vec_from_p2_to_p1);
        double charge_field_coeff_p2 = K_MAGNETIC * p2.charge * inverse_softened_distance_cubed;
        Vec3 dipole_force_on_p1_from_p2_moving_charge =
            (mu1_cross_v2 - 3.0 * mu1_cross_v2_dot_rhat * unit_vec_from_p2_to_p1) * charge_field_coeff_p2;

        p1.dipole_with_moving_charge_forces += dipole_force_on_p1_from_p2_moving_charge;
        p2.dipole_with_moving_charge_forces -= dipole_force_on_p1_from_p2_moving_charge;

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
            then apply the Lorentz force in calcEnergyForParticle_refactored.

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
                                           cross(p1.vel, unit_dist_vec);

        // Total B-field at p2 from p1 (both dipole and moving charge contributions)
        Vec3 B_total_from_p1_at_p2 = B_dipole_from_p1_at_p2 + B_biot_savart_from_p1_at_p2;
        p2.B_field += B_total_from_p1_at_p2;

        // B-field at p1's location from p2's dipole
        Vec3 dipole_field_projection_from_p2 = 3.0 * p2_moment_dot_rhat * unit_vec_from_p2_to_p1;
        Vec3 B_dipole_from_p2_at_p1 = (K_MAGNETIC / softened_distance_cubed) *
                                      (dipole_field_projection_from_p2 - p2_dipole_moment);

        // B-field at p1's location from p2's moving charge (Biot-Savart)
        Vec3 B_biot_savart_from_p2_at_p1 = (K_MAGNETIC * p2.charge / dist_mag_squared_safe) *
                                           cross(p2.vel, unit_vec_from_p2_to_p1);

        // Total B-field at p1 from p2 (both dipole and moving charge contributions)
        Vec3 B_total_from_p2_at_p1 = B_dipole_from_p2_at_p1 + B_biot_savart_from_p2_at_p1;
        p1.B_field += B_total_from_p2_at_p1;

        // Detailed logging (optional)
#if used
        if (ctx.log_magnet_details.load())
        {
            std::ostringstream detail;
            detail << "REFACTORED mag-detail pair "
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

    void calcEnergyForParticle_refactored(Particle &p, SimulationContext &ctx, double dt)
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
                oss << "REFACTORED dipole-force-anomaly\n"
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
        p.pos = p.pos + p.vel * dt;

        // Energy calculations and clamping
        double ke = 0.5 * p.mass * magnitude_sq(p.vel);
        double total_energy = ke;
        double pe = 0;

        if (p.type == ELECTRON)
        {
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
                        p.vel = p.vel * 0.9;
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
        }

        double min_dist_sq_this_step = std::numeric_limits<double>::max();

        for (size_t i = 0; i < ctx->particles.size(); ++i)
        {
            for (size_t j = i + 1; j < ctx->particles.size(); ++j)
            {
                auto &p2 = ctx->particles[j];
                auto &p1 = ctx->particles[i];
#if USE_REFACTORED_MAGNETIC_FORCES
                double dist_mag_sq = calcPairForces_refactored(p1, p2, *ctx);
#else
                double dist_mag_sq = calcPairForces(p1, p2, *ctx);
#endif
                if (dist_mag_sq < min_dist_sq_this_step)
                {
                    min_dist_sq_this_step = dist_mag_sq;
                }
            }
        }

        // Used when we want extra logging if particles are close
        ctx->min_particle_dist_sq = min_dist_sq_this_step;

        for (size_t particle_idx = 0; particle_idx < ctx->particles.size(); ++particle_idx)
        {
            auto &p = ctx->particles[particle_idx];
#if USE_REFACTORED_MAGNETIC_FORCES
            calcEnergyForParticle_refactored(p, *ctx, dt);
#else
            calcEnergyForParticle(p, *ctx, dt);
#endif
        }

        enforceEscapeRadius(*ctx);

        sim_time += dt;
        ctx->simulation_time = sim_time;
        ctx->time_steps_this_frame++;
        ctx->n_time_steps++;
    }
}
