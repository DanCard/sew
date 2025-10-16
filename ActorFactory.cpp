#include "ActorFactory.h"
#include "Constants.h"

#include <vtkActor.h>
#include <vtkArrowSource.h>
#include <vtkCellArray.h>
#include <vtkElevationFilter.h>
#include <vtkInformation.h>
#include <vtkInformationIntegerKey.h>
#include <vtkLODActor.h>
#include <vtkLookupTable.h>
#include <vtkPoints.h>
#include <vtkPolyData.h>
#include <vtkPolyDataMapper.h>
#include <vtkPolyLine.h>
#include <vtkParametricFunctionSource.h>
#include <vtkParametricTorus.h>
#include <vtkCylinderSource.h>
#include <vtkSuperquadricSource.h>
#include <vtkProperty.h>
#include <vtkSphereSource.h>
#include <vtkTransform.h>
#include <vtkTransformPolyDataFilter.h>
#include <vtkTubeFilter.h>
#include <vtkVertex.h>
#include <vtkConeSource.h>

#include <random>
#include <cmath>

// Internal key to tag actors with particle indices
static vtkInformationIntegerKey *PARTICLE_INDEX_KEY = vtkInformationIntegerKey::MakeKey("ParticleIndex", "AtomSim");

static vtkSmartPointer<vtkLookupTable> MakeTwoToneLUT(const Vec3 &base, const Vec3 &contrast, int tableSize = 64)
{
    if (tableSize < 2)
        tableSize = 2;
    vtkNew<vtkLookupTable> lut;
    lut->SetNumberOfTableValues(tableSize);
    for (int i = 0; i < tableSize; ++i)
    {
        if (i < tableSize / 2)
            lut->SetTableValue(i, base[0], base[1], base[2], 1.0);
        else
            lut->SetTableValue(i, contrast[0], contrast[1], contrast[2], 1.0);
    }
    lut->Build();
    return lut.GetPointer();
}

static Vec3 random_color()
{
    static thread_local std::mt19937 gen{std::random_device{}()};
    std::uniform_real_distribution<> d(0.2, 1.0);
    return {d(gen), d(gen), d(gen)};
}

vtkSmartPointer<vtkLODActor> createParticleActor(const RenderConfig &cfg)
{
    constexpr int PARTICLE_SPHERE_THETA_RES = 16;
    constexpr int PARTICLE_SPHERE_PHI_RES = 16;

    vtkAlgorithmOutput *geometry_port = nullptr;

    vtkNew<vtkSphereSource> sphere_source;
    vtkNew<vtkParametricTorus> torus;
    vtkNew<vtkParametricFunctionSource> parametric_src;
    vtkNew<vtkCylinderSource> cylinder;
    vtkNew<vtkSuperquadricSource> superquadric;
    vtkNew<vtkArrowSource> arrow_source;
    vtkNew<vtkTransform> arrow_center_transform;
    vtkNew<vtkTransformPolyDataFilter> arrow_center_filter;
    vtkNew<vtkTransform> arrow_orient_transform;
    vtkNew<vtkTransformPolyDataFilter> arrow_orient_filter;
    vtkNew<vtkConeSource> cone_source;

    switch (cfg.geometry)
    {
    case RenderConfig::Geometry::Sphere:
        sphere_source->SetRadius(cfg.radius);
        sphere_source->SetThetaResolution(PARTICLE_SPHERE_THETA_RES);
        sphere_source->SetPhiResolution(PARTICLE_SPHERE_PHI_RES);
        geometry_port = sphere_source->GetOutputPort();
        break;
    case RenderConfig::Geometry::Torus:
        torus->SetRingRadius(cfg.radius * 0.8);
        torus->SetCrossSectionRadius(cfg.radius * 0.225);
        parametric_src->SetParametricFunction(torus);
        parametric_src->SetUResolution(64);
        parametric_src->SetVResolution(32);
        parametric_src->SetWResolution(8);
        parametric_src->Update();
        geometry_port = parametric_src->GetOutputPort();
        break;
    case RenderConfig::Geometry::Cylinder:
        cylinder->SetRadius(cfg.radius * 0.6);
        cylinder->SetHeight(cfg.radius * 3.2);
        cylinder->SetResolution(48);
        cylinder->CappingOn();
        geometry_port = cylinder->GetOutputPort();
        break;
    case RenderConfig::Geometry::Superquadric:
        superquadric->ToroidalOff();
        superquadric->SetThetaRoundness(0.4);
        superquadric->SetPhiRoundness(1.6);
        superquadric->SetThickness(0.75);
        superquadric->SetSize(cfg.radius);
        superquadric->SetScale(1.0, 1.0, 1.4);
        superquadric->SetThetaResolution(48);
        superquadric->SetPhiResolution(24);
        geometry_port = superquadric->GetOutputPort();
        break;
    case RenderConfig::Geometry::Arrow:
        arrow_source->SetTipLength(0.35);
        arrow_source->SetTipRadius(0.12);
        arrow_source->SetShaftRadius(0.035);
        arrow_source->SetTipResolution(32);
        arrow_source->SetShaftResolution(24);

        arrow_center_transform->Identity();
        arrow_center_transform->Translate(-0.5, 0.0, 0.0);
        arrow_center_filter->SetInputConnection(arrow_source->GetOutputPort());
        arrow_center_filter->SetTransform(arrow_center_transform);

        arrow_orient_transform->Identity();
        arrow_orient_transform->RotateY(-90.0);
        arrow_orient_transform->Scale(cfg.radius * 1.4, cfg.radius * 1.4, cfg.radius * 3.8);

        arrow_orient_filter->SetInputConnection(arrow_center_filter->GetOutputPort());
        arrow_orient_filter->SetTransform(arrow_orient_transform);
        arrow_orient_filter->Update();

        geometry_port = arrow_orient_filter->GetOutputPort();
        break;
    case RenderConfig::Geometry::Cone:
    {
        double cone_height = cfg.radius * 1.5;
        cone_source->SetRadius(cfg.radius * 0.6);
        cone_source->SetHeight(cone_height);
        cone_source->SetResolution(48);
        cone_source->SetDirection(0.0, 0.0, 1.0);
        cone_source->SetCenter(0.0, 0.0, cone_height * 0.25);
        geometry_port = cone_source->GetOutputPort();
        break;
    }
    }

    vtkNew<vtkPolyDataMapper> high_lod_mapper;
    if (cfg.twoTone && cfg.geometry == RenderConfig::Geometry::Sphere)
    {
        vtkNew<vtkElevationFilter> elevation;
        elevation->SetInputConnection(geometry_port);
        Vec3 dir = cfg.splitDir;
        if (magnitude_sq(dir) == 0.0)
        {
            dir = {0.0, 1.0, 0.0};
        }
        Vec3 u = normalize(dir);
        Vec3 lowP = {-u[0] * cfg.radius, -u[1] * cfg.radius, -u[2] * cfg.radius};
        Vec3 highP = {u[0] * cfg.radius, u[1] * cfg.radius, u[2] * cfg.radius};
        elevation->SetLowPoint(lowP[0], lowP[1], lowP[2]);
        elevation->SetHighPoint(highP[0], highP[1], highP[2]);
        elevation->SetScalarRange(0.0, 1.0);

        Vec3 c2 = random_color();
        vtkSmartPointer<vtkLookupTable> lut = MakeTwoToneLUT(cfg.baseColor, c2, 64);

        high_lod_mapper->SetInputConnection(elevation->GetOutputPort());
        high_lod_mapper->ScalarVisibilityOn();
        high_lod_mapper->SetLookupTable(lut);
        high_lod_mapper->SetScalarRange(0.0, 1.0);
    }
    else
    {
        high_lod_mapper->SetInputConnection(geometry_port);
        high_lod_mapper->ScalarVisibilityOff();
    }

    vtkNew<vtkPoints> points;
    points->InsertNextPoint(0, 0, 0);
    vtkNew<vtkPolyData> polydata;
    polydata->SetPoints(points);
    vtkNew<vtkVertex> vertex;
    vertex->GetPointIds()->SetId(0, 0);
    vtkNew<vtkCellArray> vertices;
    vertices->InsertNextCell(vertex);
    polydata->SetVerts(vertices);

    vtkNew<vtkPolyDataMapper> low_lod_mapper;
    low_lod_mapper->SetInputData(polydata);
    low_lod_mapper->ScalarVisibilityOff();

    vtkNew<vtkLODActor> lod_actor;
    lod_actor->AddLODMapper(high_lod_mapper);
    if (cfg.geometry != RenderConfig::Geometry::Arrow)
    {
        lod_actor->AddLODMapper(low_lod_mapper);
    }
    lod_actor->GetProperty()->SetColor(cfg.baseColor[0], cfg.baseColor[1], cfg.baseColor[2]);
    lod_actor->GetProperty()->SetOpacity(1.0);
    constexpr double LOD_POINT_SIZE_MULTIPLIER = 100.0;
    lod_actor->GetProperty()->SetPointSize(cfg.radius * LOD_POINT_SIZE_MULTIPLIER);

    lod_actor->GetProperty()->SetDiffuse(0.8);
    lod_actor->GetProperty()->SetAmbient(0.2);
    lod_actor->GetProperty()->SetSpecular(0.2);
    lod_actor->GetProperty()->SetSpecularPower(20.0);

    return lod_actor;
}

vtkSmartPointer<vtkLODActor> createParticleActor(const Vec3 &color_rgb,
                                                 double radius,
                                                 const Vec3 &split_dir,
                                                 bool two_tone,
                                                 RenderConfig::Geometry geometry)
{
    RenderConfig cfg;
    cfg.baseColor = color_rgb;
    cfg.radius = radius;
    cfg.splitDir = split_dir;
    cfg.twoTone = two_tone;
    cfg.geometry = geometry;
    return createParticleActor(cfg);
}

ForceArrowComponents createForceArrowActor(const Vec3 &color_rgb)
{
    vtkNew<vtkArrowSource> arrow_source;
    arrow_source->SetTipLength(0.25);
    arrow_source->SetTipRadius(0.05);
    arrow_source->SetShaftRadius(0.01);
    arrow_source->SetShaftResolution(16);
    arrow_source->SetTipResolution(24);

    vtkNew<vtkPolyDataMapper> mapper;
    mapper->SetInputConnection(arrow_source->GetOutputPort());

    vtkNew<vtkActor> actor;
    actor->SetMapper(mapper);
    actor->GetProperty()->SetColor(color_rgb[0], color_rgb[1], color_rgb[2]);
    actor->GetProperty()->SetOpacity(0.8);
    actor->GetProperty()->SetLighting(false);
    actor->PickableOff();

    vtkNew<vtkTransform> transform;
    transform->PostMultiply();
    actor->SetUserTransform(transform);

    ForceArrowComponents components;
    components.actor = actor;
    components.transform = transform;
    return components;
}

namespace
{
    vtkSmartPointer<vtkPolyData> buildDipoleFieldLines()
    {
        constexpr int NUM_FIELD_LINES = 8;
        constexpr int SAMPLES_PER_LINE = 64;
        constexpr double THETA_EPSILON = 0.12; // Avoid singularity at poles.
        constexpr double R0 = 1.0;

        vtkNew<vtkPoints> points;
        vtkNew<vtkCellArray> lines;

        points->SetDataTypeToDouble();

        vtkIdType point_id = 0;
        for (int line = 0; line < NUM_FIELD_LINES; ++line)
        {
            double phi = (2.0 * PI * line) / NUM_FIELD_LINES;
            vtkNew<vtkPolyLine> poly_line;
            poly_line->GetPointIds()->SetNumberOfIds(SAMPLES_PER_LINE);

            for (int sample = 0; sample < SAMPLES_PER_LINE; ++sample)
            {
                double t = THETA_EPSILON + (PI - 2.0 * THETA_EPSILON) * static_cast<double>(sample) / (SAMPLES_PER_LINE - 1);
                double sin_t = std::sin(t);
                double cos_t = std::cos(t);
                double r = R0 * sin_t * sin_t;
                double radial_component = r * sin_t;
                double x = radial_component * std::cos(phi);
                double y = radial_component * std::sin(phi);
                double z = r * cos_t;

                points->InsertNextPoint(x, y, z);
                poly_line->GetPointIds()->SetId(sample, point_id++);
            }

            lines->InsertNextCell(poly_line);
        }

        vtkNew<vtkPolyData> poly_data;
        poly_data->SetPoints(points);
        poly_data->SetLines(lines);
        return poly_data.GetPointer();
    }
} // namespace

FieldLineComponents createDipoleFieldActor(const Vec3 &color_rgb)
{
    vtkSmartPointer<vtkPolyData> base_field = buildDipoleFieldLines();

    vtkNew<vtkTubeFilter> tube;
    tube->SetInputData(base_field);
    tube->SetRadius(0.0001); // Keep tubing thin so field lines stay subtle
    tube->SetNumberOfSides(12);
    tube->CappingOn();

    vtkNew<vtkPolyDataMapper> mapper;
    mapper->SetInputConnection(tube->GetOutputPort());

    vtkNew<vtkActor> actor;
    actor->SetMapper(mapper);
    actor->GetProperty()->SetColor(color_rgb[0], color_rgb[1], color_rgb[2]);
    actor->GetProperty()->SetOpacity(0.35);
    actor->GetProperty()->SetLighting(false);
    actor->PickableOff();

    vtkNew<vtkTransform> transform;
    transform->PostMultiply();
    actor->SetUserTransform(transform);

    FieldLineComponents components;
    components.actor = actor;
    components.transform = transform;
    return components;
}

void TagParticleIndex(vtkProp *prop, int index)
{
    if (!prop)
        return;
    if (!prop->GetPropertyKeys())
    {
        vtkNew<vtkInformation> keys;
        prop->SetPropertyKeys(keys);
    }
    prop->GetPropertyKeys()->Set(PARTICLE_INDEX_KEY, index);
}

int ReadParticleIndex(vtkProp *prop)
{
    if (!prop || !prop->GetPropertyKeys())
        return -1;
    if (!prop->GetPropertyKeys()->Has(PARTICLE_INDEX_KEY))
        return -1;
    return prop->GetPropertyKeys()->Get(PARTICLE_INDEX_KEY);
}
