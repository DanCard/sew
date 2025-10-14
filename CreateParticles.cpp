#include "CreateParticles.h"
#include "ActorFactory.h"
#include "Constants.h"

#include <random>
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

static void createParticles(SimulationContext &ctx, int count, ParticleType type, std::mt19937 &gen, int index)
{
    constexpr double PARTICLE_BASE_RADIUS = 1e-13;
    std::uniform_real_distribution<> phase_dist(0.0, 2.0 * PI);
    double random_pair_offset = 0.0;
    double spawn_radius = PARTICLE_BASE_RADIUS * std::cbrt(count);
    if (type == ELECTRON)
    {
        spawn_radius *= 2;
    }
    std::uniform_real_distribution<> pos_dist(-spawn_radius, spawn_radius);

    cout << "  type: " << type << enable_plain_vec_format;

    for (int i = 0; i < count; ++i)
    {
        ctx.particles.emplace_back();
        Particle &p = ctx.particles.back();
        p.index = i + index;
        p.type = type;
        p.mass = (type == ELECTRON) ? M_ELECTRON : M_PROTON;
        p.base_charge = (type == ELECTRON) ? -E_CHARGE : E_CHARGE;
        p.frequency = (type == ELECTRON) ? F_ELECTRON : F_PROTON;
        /*
        if (count == 1 && type == PROTON)
        {
            p.pos = {0, 0, 0};
        }
        else
        {
        */
        p.pos = {pos_dist(gen), pos_dist(gen), pos_dist(gen)};
        // }
        cout << "  i " << i << " " << p.pos;
        p.color = (type == ELECTRON) ? createBiasedRandomColor(RED_BIAS) : createBiasedRandomColor(BLUE_BIAS);
        constexpr double ELECTRON_ACTOR_RADIUS = 0.005;
        constexpr double PROTON_ACTOR_RADIUS = ELECTRON_ACTOR_RADIUS * 0.5;
        double actor_radius = (type == ELECTRON) ? ELECTRON_ACTOR_RADIUS : PROTON_ACTOR_RADIUS;
        bool two_tone = false;
        RenderConfig::Geometry geo = (type == PROTON) ? RenderConfig::Geometry::Superquadric : RenderConfig::Geometry::Torus;
        p.actor = createParticleActor(p.color, actor_radius, Vec3{0.0, 1.0, 0.0}, two_tone, geo);
        TagParticleIndex(p.actor, static_cast<int>(ctx.particles.size() - 1));
        p.actor_transform = vtkSmartPointer<vtkTransform>::New();
        p.actor_transform->PostMultiply();
        p.actor_transform->Identity();
        p.actor->SetUserTransform(p.actor_transform);
        p.actor->SetPosition(0.0, 0.0, 0.0);
        p.actor->SetScale(1.0, 1.0, 1.0);
        p.align_actor_with_magnet = true;
        if (type == ELECTRON)
        {
            // Widen the torus in the dipole plane so an aligned electron still reads as a ring.
            p.actor_local_scale = {1.1, 1.1, 1.0};
        }
        else
        {
            // Stretch the proton superquadric along the dipole axis to give it a distinct prolate profile.
            p.actor_local_scale = {0.9, 0.9, 1.3};
        }

        constexpr Vec3 ELECTRON_FORCE_COLOR{0.95, 0.35, 0.35};
        constexpr Vec3 PROTON_FORCE_COLOR{0.25, 0.55, 0.95};
        ForceArrowComponents electron_arrow = createForceArrowActor(ELECTRON_FORCE_COLOR);
        ForceArrowComponents proton_arrow = createForceArrowActor(PROTON_FORCE_COLOR);
        constexpr Vec3 TOTAL_ELECTRIC_FORCE_COLOR{0.35, 0.95, 0.35};
        constexpr Vec3 TOTAL_FORCE_COLOR{0.95, 0.95, 0.95};
        constexpr Vec3 MAG_FORCE_COLOR{0.95, 0.85, 0.25};
#if ENABLE_LORENTZ_FORCE
        constexpr Vec3 LORENTZ_FORCE_COLOR{0.95, 0.55, 0.85};
#endif
        ForceArrowComponents total_electric_arrow = createForceArrowActor(TOTAL_ELECTRIC_FORCE_COLOR);
        ForceArrowComponents total_arrow = createForceArrowActor(TOTAL_FORCE_COLOR);
        ForceArrowComponents mag_arrow = createForceArrowActor(MAG_FORCE_COLOR);
#if ENABLE_LORENTZ_FORCE
        ForceArrowComponents lorentz_arrow = createForceArrowActor(LORENTZ_FORCE_COLOR);
#endif
        FieldLineComponents field_lines = createDipoleFieldActor(p.color);
        p.electron_force_actor = electron_arrow.actor;
        p.electron_force_transform = electron_arrow.transform;
        p.proton_force_actor = proton_arrow.actor;
        p.proton_force_transform = proton_arrow.transform;
        p.total_electric_force_actor = total_electric_arrow.actor;
        p.total_electric_force_transform = total_electric_arrow.transform;
        p.total_force_actor = total_arrow.actor;
        p.total_force_transform = total_arrow.transform;
        p.magnetic_force_actor = mag_arrow.actor;
        p.magnetic_force_transform = mag_arrow.transform;
        p.magnetic_field_actor = field_lines.actor;
        p.magnetic_field_transform = field_lines.transform;
#if ENABLE_LORENTZ_FORCE
        p.lorentz_force_actor = lorentz_arrow.actor;
        p.lorentz_force_transform = lorentz_arrow.transform;
#endif
        p.electron_force_actor->SetVisibility(false);
        p.proton_force_actor->SetVisibility(false);
        p.total_electric_force_actor->SetVisibility(false);
        p.total_force_actor->SetVisibility(false);
        p.magnetic_force_actor->SetVisibility(false);
        p.magnetic_field_actor->SetVisibility(false);
#if ENABLE_LORENTZ_FORCE
        p.lorentz_force_actor->SetVisibility(false);
#endif

        p.base_magnet = (type == ELECTRON) ? BOHR_MAGNETON : NUCLEAR_MAGNETON;
        p.base_magnet = PARTICLE_MAGNETON;
        p.base_magnet = BOHR_MAGNETON;
        p.magnet_dir = {0.0, 1.0, 0.0};

        if (USE_HALF_WAVE_PHASE_OFFSETS)
        {
            p.phase_offset = random_pair_offset;
            random_pair_offset += PI;
            cout << "  offset: " << p.phase_offset;
        }
        else if (i % 2 == 0)
        {
            random_pair_offset = phase_dist(gen);
            p.phase_offset = random_pair_offset;
        }
        else
        {
            p.phase_offset = random_pair_offset + PI;
        }
    }
    cout << "\n";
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
