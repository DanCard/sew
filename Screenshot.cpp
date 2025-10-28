#include "Screenshot.h"

#include <vtkRenderWindow.h>
#include <vtkWindowToImageFilter.h>
#include <vtkImageData.h>
#include <vtkPNGWriter.h>
#include <vtkNew.h>

#include <iostream>
#include <iomanip>
#include <sstream>
#include <chrono>
#include <ctime>

#include "Types.h"

#if defined(_WIN32)
#include <direct.h>
#define mkdir_cross_platform(path) _mkdir(path)
#else
#include <sys/stat.h>
#define mkdir_cross_platform(path) mkdir(path, 0755)
#endif

// Helper to generate the new filename format
std::string generateScreenshotFilename(SimulationContext &ctx)
{
    int count = ctx.screenshot_counter++;
    std::ostringstream filename;
    filename << ctx.screenshot_session_dir << "/"
             << std::setfill('0') << std::setw(4) << count << ".png";
    return filename.str();
}

void saveScreenshot(vtkRenderWindow *renWin, SimulationContext &ctx)
{
    if (!renWin)
    {
        std::cerr << "Error: Cannot save screenshot - render window is null" << std::endl;
        return;
    }

    std::string filename = generateScreenshotFilename(ctx);

    // Capture the render window
    vtkNew<vtkWindowToImageFilter> windowToImageFilter;
    windowToImageFilter->SetInput(renWin);
    windowToImageFilter->SetScale(1); // Full resolution
    windowToImageFilter->SetInputBufferTypeToRGB();
    windowToImageFilter->ReadFrontBufferOff(); // Read from back buffer for consistency
    windowToImageFilter->Update();

    // Write to PNG file
    vtkNew<vtkPNGWriter> writer;
    writer->SetFileName(filename.c_str());
    writer->SetInputConnection(windowToImageFilter->GetOutputPort());
    writer->Write();

    static int screenshot_reported = false;
    if (!screenshot_reported)
    {
        std::cout << "Screenshot saved: " << filename << std::endl;
        screenshot_reported = true;
    }
}

void saveScreenshotFromImageData(vtkImageData *imageData, SimulationContext &ctx)
{
    if (!imageData)
    {
        std::cerr << "Error: Cannot save screenshot - image data is null" << std::endl;
        return;
    }

    std::string filename = generateScreenshotFilename(ctx);

    // Write to PNG file
    vtkNew<vtkPNGWriter> writer;
    writer->SetFileName(filename.c_str());
    writer->SetInputData(imageData);
    writer->Write();

    static int screenshot_reported = false;
    if (!screenshot_reported)
    {
        std::cout << "Screenshot saved from buffer: " << filename << std::endl;
        screenshot_reported = true;
    }
}
