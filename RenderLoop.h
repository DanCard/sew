#pragma once

class vtkObject;

#include "Types.h"

void handlePeriodicLogging(SimContext* ctx);
void vtkTimerCallback(vtkObject*, unsigned long, void* client_data, void*);
