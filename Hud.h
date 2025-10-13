#pragma once

class vtkRenderer;
class vtkRenderWindowInteractor;

#include "Types.h"

void SetupUI(vtkRenderer* renderer, vtkRenderWindowInteractor* interactor, SimulationContext& ctx);
void updateUI(SimulationContext* ctx);

