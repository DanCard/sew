#pragma once

#include <string>

#include "SimContext.h"

class vtkRenderWindow;
class vtkImageData;

// Create logs/screenshots directory and save a screenshot with timestamp
void saveScreenshot(vtkRenderWindow* renWin, SimContext& ctx);

// Save a screenshot from an existing vtkImageData object
void saveScreenshotFromImageData(vtkImageData* imageData, SimContext& ctx);
