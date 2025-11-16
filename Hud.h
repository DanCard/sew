#pragma once

class vtkRenderer;
class vtkRenderWindowInteractor;

#include "SimContext.h"

void SetupUI(vtkRenderer* renderer, vtkRenderWindowInteractor* interactor, SimContext& ctx);
void updateUI(SimContext* ctx);
