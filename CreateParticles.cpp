#include "CreateParticles.h"
#include "ActorFactory.h"
#include "Constants.h"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <random>
#include <sstream>
#include <vector>
#include <vtkTransform.h>

enum ColorBias
{
    RED_BIAS,
    BLUE_BIAS
};

static Vec3 createBiasedRandomColor(ColorBias bias)
{
    std::random_device rd;
    std::mt19937 gen(rd());
    std::uniform_real_distribution<> high_dist(0.2, 1.0);
    std::uniform_real_distribution<> low_dist(0.1, 1.0);

    if (bias == RED_BIAS)
    {
        return {high_dist(gen), low_dist(gen), low_dist(gen)};
    }
    else
    {
        return {low_dist(gen), low_dist(gen), high_dist(gen)};
    }
}

static std::vector<Vec3> generateProtonPositions(int count, double target_radius)
{
    std::vector<Vec3> positions;
    if (count <= 0)
    {
        return positions;
    }

    if (count == 1)
    {
        positions.emplace_back(Vec3{0.0, 0.0, 0.0});
        return positions;
    }

    positions.reserve(static_cast<std::size_t>(count));
    const double GOLDEN_ANGLE = PI * (3.0 - std::sqrt(5.0));
    const double offset = 2.0 / static_cast<double>(count);
    for (int i = 0; i < count; ++i)
    {
        double y = ((static_cast<double>(i) * offset) - 1.0) + offset * 0.5;
        double r = std::sqrt(std::max(0.0, 1.0 - y * y));
        double phi = GOLDEN_ANGLE * static_cast<double>(i);
        double x = std::cos(phi) * r;
        double z = std::sin(phi) * r;
        Vec3 dir = {x, y, z};
        double mag = magnitude(dir);
        if (mag == 0.0)
        {
            dir = {1.0, 0.0, 0.0};
        }
        else
        {
            dir = dir / mag;
        }
        positions.emplace_back(dir);
    }

    std::vector<Vec3> forces(static_cast<std::size_t>(count), Vec3{0.0, 0.0, 0.0});
    constexpr int RELAX_ITERS = 200;
    constexpr double STEP = 0.2;
    constexpr double MIN_DISTANCE_SQ = 1e-4;

    for (int iter = 0; iter < RELAX_ITERS; ++iter)
    {
        for (auto &force : forces)
        {
            force = Vec3{0.0, 0.0, 0.0};
        }

        for (int i = 0; i < count; ++i)
        {
            for (int j = i + 1; j < count; ++j)
            {
                Vec3 diff = positions[i] - positions[j];
                double dist_sq = magnitude_sq(diff);
                dist_sq = std::max(dist_sq, MIN_DISTANCE_SQ);
                double dist = std::sqrt(dist_sq);
                Vec3 repulse = diff / (dist_sq * dist);
                forces[static_cast<std::size_t>(i)] += repulse;
                forces[static_cast<std::size_t>(j)] -= repulse;
            }
        }

        double max_move_sq = 0.0;
        for (int i = 0; i < count; ++i)
        {
            Vec3 delta = forces[static_cast<std::size_t>(i)] * STEP;
            positions[static_cast<std::size_t>(i)] += delta;
            double mag = magnitude(positions[static_cast<std::size_t>(i)]);
            if (mag == 0.0)
            {
                positions[static_cast<std::size_t>(i)] = Vec3{1.0, 0.0, 0.0};
                mag = 1.0;
            }
            positions[static_cast<std::size_t>(i)] = positions[static_cast<std::size_t>(i)] / mag;
            max_move_sq = std::max(max_move_sq, magnitude_sq(delta));
        }

        if (max_move_sq < 1e-6)
        {
            break;
        }
    }

    for (auto &pos : positions)
    {
        pos = pos * target_radius;
    }

    return positions;
}

static void createParticles(SimulationContext &ctx, size_t count, ParticleType type, std::mt19937 &gen, size_t index)
{
    constexpr double PARTICLE_BASE_RADIUS = 1e-13;
    constexpr double PROTON_NUCLEAR_RADIUS_R0 = 1.2e-15; // R ≈ R0 * A^(1/3) for nuclei
    std::uniform_real_distribution<> phase_dist(0.0, 2.0 * PI);
    double pair_base_phase = 0.0;

    double spawn_radius = PARTICLE_BASE_RADIUS * std::cbrt(count);
    // Theory doesn't work with measured nucleus.  Multiply by xx to make theory work.
    spawn_radius = PROTON_NUCLEAR_RADIUS_R0 * std::cbrt(count) * 50; // 50 = cheat to get things to work.
    if (type == PROTON)
    {
        std::ostringstream log;
        log << std::scientific << std::setprecision(2)
            << "  proton spawn radius target=" << spawn_radius
            << " count=" << count << "\n";
        std::cout << log.str();
    }
    // else
    // {
    //     spawn_radius *= 1.35;
    // }
    std::vector<Vec3> proton_positions;
    if (type == PROTON)
    {
        proton_positions = generateProtonPositions(count, spawn_radius);
    }
    std::uniform_real_distribution<> pos_dist(-spawn_radius * 1.0, spawn_radius * 1.0);
    std::uniform_real_distribution<> pos_dis2(-spawn_radius * 1.75, spawn_radius * 1.75);

    // std::cout << "type: " << ((type == ELECTRON) ? "Electron" : "Proton") << enable_plain_vec_format;

    for (size_t i = 0; i < count; ++i)
    {
        ctx.particles.emplace_back();
        Particle &p = ctx.particles.back();
        p.index = i + index;
        p.type = type;
        p.type_str = (type == ELECTRON) ? "E" : "p";
        p.short_name = p.type_str + std::to_string(p.index);
        p.mass = (type == ELECTRON) ? M_ELECTRON : M_PROTON;
        p.base_charge = (type == ELECTRON) ? -E_CHARGE : E_CHARGE;
        p.frequency = (type == ELECTRON) ? F_ELECTRON : F_PROTON;
        p.base_magnet = (type == ELECTRON) ? BOHR_MAGNETON : PROTON_MAGNETIC_MOMENT;
        p.base_magnet = (type == ELECTRON) ? PARTICLE_MAGNETON : PROTON_MAGNETIC_MOMENT;
        // p.base_magnet = BOHR_MAGNETON;
        // p.base_magnet = PARTICLE_MAGNETON;
        p.magnet_dir = {0.0, 1.0, 0.0};

        if (USE_HALF_WAVE_PHASE_OFFSETS)
        {
            // Sequential mode: Each particle gets phase 0, π, 2π, 3π, ...
            // This causes alternating magnetic moment directions
            p.phase_offset = pair_base_phase;
            pair_base_phase += PI;
            std::cout << "  offset: " << p.phase_offset;
        }
        else
        {
            int phase_offset = 0;
            // Paired random mode: Pairs of particles share a random base phase
            // Even-indexed particles get a new random phase
            // Odd-indexed particles get their partner's phase + π
            if (i % 2 == 0)
                pair_base_phase = phase_dist(gen);
            else
                phase_offset = PI;
            p.phase_offset = pair_base_phase + phase_offset;
        }

        /*
        if (count == 1 && type == PROTON)
        {
            p.pos = {0, 0, 0};
        }
        else
        {
        */
        if (type == PROTON)
        {
            p.pos = proton_positions[static_cast<std::size_t>(i)];
        }
        else
        {
            // Put the high charge particles closer to center.  Put the low charge / high magnetic particles further away.
            if (i % 2 == 0)
                p.pos = {pos_dist(gen), pos_dist(gen), pos_dist(gen)};
            else
                p.pos = {pos_dis2(gen), pos_dis2(gen), pos_dis2(gen)};
        }
        // }
        std::cout << "  i " << i << p.short_name << " r=" << std::setprecision(1) << magnitude(p.pos) << " pos=" << p.pos;
        p.color = (type == ELECTRON) ? createBiasedRandomColor(RED_BIAS) : createBiasedRandomColor(BLUE_BIAS);
        constexpr double ACTOR_RADIUS = 0.005;
        double actor_radius = (type == PROTON) ? ACTOR_RADIUS * 0.5 : ACTOR_RADIUS;
        RenderConfig::Geometry geo = (type == PROTON) ? RenderConfig::Geometry::Cone : RenderConfig::Geometry::Arrow;
        p.actor = createParticleActor(p.color, actor_radius, Vec3{0.0, 1.0, 0.0}, geo);
        TagParticleIndex(p.actor, static_cast<int>(ctx.particles.size() - 1));
        p.actor_transform = vtkSmartPointer<vtkTransform>::New();
        p.actor_transform->PostMultiply();
        p.actor_transform->Identity();
        p.actor->SetUserTransform(p.actor_transform);
        p.actor->SetPosition(0.0, 0.0, 0.0);
        p.actor->SetScale(1.0, 1.0, 1.0);
        p.align_actor_with_magnet = true;
        if (type == PROTON)
        {
            // Keep cones modestly elongated while capping overall size.
            p.actor_local_scale = {1.0, 1.0, 1.1};
        }
        else
        {
            p.actor_local_scale = {1.0, 1.0, 1.0};
        }

        constexpr Vec3 ELECTRON_FORCE_COLOR{0.95, 0.60, 0.20}; // Orange
        constexpr Vec3 PROTON_FORCE_COLOR{0.25, 0.55, 0.95};
        ForceArrowComponents electron_arrow = createForceArrowActor(ELECTRON_FORCE_COLOR);
        ForceArrowComponents proton_arrow = createForceArrowActor(PROTON_FORCE_COLOR);
        constexpr Vec3 TOTAL_ELECTRIC_FORCE_COLOR{0.35, 0.95, 0.35};
        constexpr Vec3 TOTAL_FORCE_COLOR{0.95, 0.95, 0.95};
        constexpr Vec3 DIPOLE_WITH_MOVING_CHARGE_FORCE_COLOR{0.95, 0.85, 0.25};
        constexpr Vec3 DIPOLE_FORCE_COLOR{0.95, 0.45, 0.85};        // Pink
        constexpr Vec3 MOVING_CHARGE_FORCE_COLOR{0.95, 0.30, 0.30}; // Red for Lorentz force
        ForceArrowComponents total_electric_arrow = createForceArrowActor(TOTAL_ELECTRIC_FORCE_COLOR);
        ForceArrowComponents total_arrow = createForceArrowActor(TOTAL_FORCE_COLOR);
        ForceArrowComponents dipole_with_moving_charge_arrow = createForceArrowActor(DIPOLE_WITH_MOVING_CHARGE_FORCE_COLOR);
        ForceArrowComponents dipole_arrow = createForceArrowActor(DIPOLE_FORCE_COLOR);
        ForceArrowComponents moving_charge_arrow = createForceArrowActor(MOVING_CHARGE_FORCE_COLOR);
        FieldLineComponents field_lines = createDipoleFieldActor(p.color);
        p.electron_force_actor = electron_arrow.actor;
        p.electron_force_transform = electron_arrow.transform;
        p.proton_force_actor = proton_arrow.actor;
        p.proton_force_transform = proton_arrow.transform;
        p.total_electric_force_actor = total_electric_arrow.actor;
        p.total_electric_force_transform = total_electric_arrow.transform;
        p.total_force_actor = total_arrow.actor;
        p.total_force_transform = total_arrow.transform;
        p.dipole_with_moving_charge_forces_actor = dipole_with_moving_charge_arrow.actor;
        p.dipole_with_moving_charge_forces_transform = dipole_with_moving_charge_arrow.transform;
        p.dipole_dipole_force_actor = dipole_arrow.actor;
        p.dipole_dipole_force_transform = dipole_arrow.transform;
        p.moving_charge_force_actor = moving_charge_arrow.actor;
        p.moving_charge_force_transform = moving_charge_arrow.transform;
        p.magnetic_field_actor = field_lines.actor;
        p.magnetic_field_transform = field_lines.transform;
        p.electron_force_actor->SetVisibility(false);
        p.proton_force_actor->SetVisibility(false);
        p.total_electric_force_actor->SetVisibility(false);
        p.total_force_actor->SetVisibility(false);
        p.dipole_with_moving_charge_forces_actor->SetVisibility(false);
        p.dipole_dipole_force_actor->SetVisibility(false);
        p.moving_charge_force_actor->SetVisibility(false);
        p.magnetic_field_actor->SetVisibility(false);
    }
    std::cout << "\n";
}

void initializeParticles(SimulationContext &ctx, int num_electrons)
{
    std::random_device rd;
    std::mt19937 gen(rd());
    createParticles(ctx, num_electrons, PROTON, gen, 0);
    createParticles(ctx, num_electrons, ELECTRON, gen, num_electrons);
    ctx.sum_of_proton_charges = num_electrons * E_CHARGE;
    ctx.min_particle_dist_sq = NO_EXTRA_LOGGING_SAFE_DISTANCE_SQ;
}
