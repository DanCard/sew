#include "SaveWindowGeometry.h"

#include <cstdlib>
#include <fstream>
#include <iostream>
#include <string>

#if defined(_WIN32)
#include <direct.h>
#else
#include <sys/stat.h>
#endif

#include <vtkRenderWindow.h>

std::string getWindowConfigPath()
{
    std::string config_dir;
    const char *home_dir = nullptr;

#if defined(_WIN32)
    home_dir = getenv("APPDATA");
    if (home_dir != nullptr)
    {
        config_dir = std::string(home_dir) + "\\AtomSim";
        _mkdir(config_dir.c_str());
    }
    else
    {
        return "atom_sim_window.conf";
    }
    return config_dir + "\\window.conf";

#elif defined(__APPLE__)
    home_dir = getenv("HOME");
    if (home_dir != nullptr)
    {
        std::string app_support_dir = std::string(home_dir) + "/Library/Application Support";
        mkdir(app_support_dir.c_str(), 0755);
        config_dir = app_support_dir + "/AtomSim";
        mkdir(config_dir.c_str(), 0755);
    }
    else
    {
        return "atom_sim_window.conf";
    }
    return config_dir + "/window.conf";

#else
    home_dir = getenv("HOME");
    if (home_dir != nullptr)
    {
        config_dir = std::string(home_dir) + "/.config";
        mkdir(config_dir.c_str(), 0755);
        config_dir += "/AtomSim";
        mkdir(config_dir.c_str(), 0755);
    }
    else
    {
        return "atom_sim_window.conf";
    }
    return config_dir + "/window.conf";
#endif
}

void saveWindowGeometry(vtkRenderWindow *renWin)
{
    if (!renWin)
        return;
    std::ofstream configFile(getWindowConfigPath());
    if (configFile.is_open())
    {
        int *size = renWin->GetSize();
        int *position = renWin->GetPosition();
        configFile << size[0] << " " << size[1] << std::endl;
        configFile << position[0] << " " << position[1] << std::endl;
        std::cout << "\nSaved window geometry: "
                  << size[0] << "x" << size[1] << " at "
                  << position[0] << "," << position[1] << std::endl;
    }
    else
    {
        std::cerr << "Error: Could not open config file for writing: " << getWindowConfigPath() << std::endl;
    }
}

void loadWindowGeometry(vtkRenderWindow *renWin)
{
    if (!renWin)
        return;
    std::ifstream configFile(getWindowConfigPath());
    if (configFile.is_open())
    {
        int width, height, x, y;
        if (configFile >> width >> height >> x >> y)
        {
            renWin->SetSize(width, height);
            renWin->SetPosition(x, y);
            std::cout << "Restored window geometry: "
                      << width << "x" << height << " at "
                      << x << "," << y << std::endl;
        }
        else
        {
            std::cerr << "Could not read geometry from config file. Using defaults." << std::endl;
        }
    }
    else
    {
        std::cout << "Window config file not found. Using default geometry." << std::endl;
    }
}
