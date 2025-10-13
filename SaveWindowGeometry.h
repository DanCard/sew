#pragma once

class vtkRenderWindow;
#include <string>

// Cross-platform config file path discovery
std::string getWindowConfigPath();
void saveWindowGeometry(vtkRenderWindow* renWin);
void loadWindowGeometry(vtkRenderWindow* renWin);

