// Rendering helpers and UI for the simulation
#pragma once

#include <vtkSmartPointer.h>
// Keep Rendering.h focused on actor creation and scene utilities

class vtkActor;
class vtkLODActor;
class vtkProp;
class vtkRenderer;
class vtkRenderWindowInteractor;
class vtkObject;

#include "Types.h"

class vtkInformationIntegerKey;

// Rendering.h now focuses on scene and updates. Actor creation moved to ActorFactory.*

// Render-time updates
void updateParticleActors(SimulationContext* ctx);

// Scene setup
void SetupScene(vtkRenderer* renderer, const SimulationContext& ctx);
void SetupCamera(vtkRenderer* renderer, SimulationContext& ctx);
void RestoreInitialCameraPose(vtkRenderer* renderer, const SimulationContext& ctx);

// Camera orbit animation
void StartCameraOrbit(SimulationContext& ctx);
void UpdateCameraOrbit(vtkRenderer* renderer, SimulationContext& ctx);
