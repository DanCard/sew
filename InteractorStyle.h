#pragma once

#include <vtkInteractorStyleTrackballCamera.h>

class vtkTextActor;

#include "Types.h"

class KeyPressInteractorStyle : public vtkInteractorStyleTrackballCamera {
public:
    static KeyPressInteractorStyle* New();
    vtkTypeMacro(KeyPressInteractorStyle, vtkInteractorStyleTrackballCamera);
    void SetContext(SimulationContext* ctx);
    void SetHoverTextActor(vtkTextActor* actor);
    void OnMouseMove() override;
    void OnKeyPress() override;
    int find_furthest_moving_away();

protected:
    vtkTextActor* HoverTextActor = nullptr;
    SimulationContext* context = nullptr;
};

