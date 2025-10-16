#pragma once

#include <vtkSmartPointer.h>

class vtkProp;
class vtkLODActor;
class vtkTransform;

#include "Types.h"

struct RenderConfig {
    Vec3 baseColor {1,1,1};
    double radius = 0.1;
    Vec3 splitDir {0.0, 1.0, 0.0};
    bool twoTone = true;
    enum class Geometry {
        Sphere,
        Torus,
        Cylinder,
        Superquadric,
        Arrow,
        Cone
    } geometry = Geometry::Sphere;
};

// Create particle actor based on config
vtkSmartPointer<vtkLODActor> createParticleActor(const RenderConfig& cfg);

// Backward-compatible convenience wrappers
vtkSmartPointer<vtkLODActor> createParticleActor(const Vec3& color_rgb,
                                                double radius,
                                                const Vec3& split_dir = {0.0, 1.0, 0.0},
                                                bool two_tone = true,
                                                RenderConfig::Geometry geometry = RenderConfig::Geometry::Sphere);

struct ForceArrowComponents
{
    vtkSmartPointer<vtkActor> actor;
    vtkSmartPointer<vtkTransform> transform;
};

ForceArrowComponents createForceArrowActor(const Vec3& color_rgb);

struct FieldLineComponents
{
    vtkSmartPointer<vtkActor> actor;
    vtkSmartPointer<vtkTransform> transform;
};

FieldLineComponents createDipoleFieldActor(const Vec3& color_rgb);

// Tag/read particle index on props without exposing VTK key
void TagParticleIndex(vtkProp* prop, int index);
int ReadParticleIndex(vtkProp* prop);
