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

#include "SimContext.h"

class vtkInformationIntegerKey;

// Rendering.h now focuses on scene and updates. Actor creation moved to ActorFactory.*

// Render-time updates
void updateParticleActors(SimContext* ctx);

// Scene setup
void SetupScene(vtkRenderer* renderer, const SimContext& ctx);
void SetupCamera(vtkRenderer* renderer, SimContext& ctx);
void RestoreInitialCameraPose(vtkRenderer* renderer, const SimContext& ctx);

// Camera orbit animation
void StartCameraOrbit(SimContext& ctx);
void UpdateCameraOrbit(vtkRenderer* renderer, SimContext& ctx);
void UpdateProximityCameraFocus(SimContext& ctx);
