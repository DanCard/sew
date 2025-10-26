#include "Screenshot.h"

#include <vtkRenderWindow.h>
#include <vtkWindowToImageFilter.h>
#include <vtkPNGWriter.h>
#include <vtkNew.h>

#include <iostream>
#include <iomanip>
#include <sstream>
#include <chrono>
#include <ctime>

#if defined(_WIN32)
#include <direct.h>
#define mkdir_cross_platform(path) _mkdir(path)
#else
#include <sys/stat.h>
#define mkdir_cross_platform(path) mkdir(path, 0755)
#endif

void saveScreenshot(vtkRenderWindow* renWin, const std::string& prefix)
{
    if (!renWin)
    {
        std::cerr << "Error: Cannot save screenshot - render window is null" << std::endl;
        return;
    }

    // Create logs directory if it doesn't exist
    mkdir_cross_platform("logs");

    // Create logs/screenshots directory if it doesn't exist
    mkdir_cross_platform("logs/screenshots");

    // Generate timestamp in the same format as physics logs: YYYYMMDD-HHMMSS
    auto now = std::chrono::system_clock::now();
    auto time_t_now = std::chrono::system_clock::to_time_t(now);
    std::tm tm_now;
#if defined(_WIN32)
    localtime_s(&tm_now, &time_t_now);
#else
    localtime_r(&time_t_now, &tm_now);
#endif

    std::ostringstream filename;
    filename << "logs/screenshots/" << prefix << "-"
             << std::setfill('0') << std::setw(4) << (tm_now.tm_year + 1900)
             << std::setfill('0') << std::setw(2) << (tm_now.tm_mon + 1)
             << std::setfill('0') << std::setw(2) << tm_now.tm_mday << "-"
             << std::setfill('0') << std::setw(2) << tm_now.tm_hour
             << std::setfill('0') << std::setw(2) << tm_now.tm_min
             << std::setfill('0') << std::setw(2) << tm_now.tm_sec
             << ".png";

    auto start_time = std::chrono::steady_clock::now();

    // Capture the render window
    vtkNew<vtkWindowToImageFilter> windowToImageFilter;
    windowToImageFilter->SetInput(renWin);
    windowToImageFilter->SetScale(1); // Full resolution
    windowToImageFilter->SetInputBufferTypeToRGB();
    windowToImageFilter->ReadFrontBufferOff(); // Read from back buffer for consistency

    auto capture_start = std::chrono::steady_clock::now();
    windowToImageFilter->Update();
    auto capture_end = std::chrono::steady_clock::now();

    auto capture_time_ms = std::chrono::duration<double, std::milli>(capture_end - capture_start).count();

    // Write to PNG file
    vtkNew<vtkPNGWriter> writer;
    writer->SetFileName(filename.str().c_str());
    writer->SetInputConnection(windowToImageFilter->GetOutputPort());

    auto write_start = std::chrono::steady_clock::now();
    writer->Write();
    auto write_end = std::chrono::steady_clock::now();

    auto write_time_ms = std::chrono::duration<double, std::milli>(write_end - write_start).count();
    auto total_time_ms = std::chrono::duration<double, std::milli>(write_end - start_time).count();

    std::cout << "Screenshot saved: " << filename.str()
              << " (capture: " << std::fixed << std::setprecision(2) << capture_time_ms << "ms"
              << ", encode+write: " << write_time_ms << "ms"
              << ", total: " << total_time_ms << "ms)" << std::endl;
}
