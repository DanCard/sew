#pragma once

class vtkRenderWindow;
#include <string>

// Create logs/screenshots directory and save a screenshot with timestamp
void saveScreenshot(vtkRenderWindow* renWin, const std::string& prefix = "screenshot");
