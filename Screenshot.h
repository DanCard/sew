#pragma once

#include "Types.h"

class vtkRenderWindow;
class vtkImageData;
#include <string>

// Create logs/screenshots directory and save a screenshot with timestamp
void saveScreenshot(vtkRenderWindow* renWin, SimContext& ctx);

// Save a screenshot from an existing vtkImageData object
void saveScreenshotFromImageData(vtkImageData* imageData, SimContext& ctx);
