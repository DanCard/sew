#include <vtkNew.h>
#include <vtkRenderWindow.h>
#include <vtkRenderWindowInteractor.h>
#include <vtkRenderer.h>
#include <vtkCallbackCommand.h>
#include <vtkCommand.h>
#include <vtkTimerLog.h>

#include <thread>
#include <string>
#include <iostream>
#include <chrono>

#include "Types.h"
#include "Constants.h"
#include "CreateParticles.h"
#include "Physics.h"
#include "Rendering.h"
#include "Hud.h"
#include "RenderLoop.h"
#include "InteractorStyle.h"
#include "SaveWindowGeometry.h"
#include "Screenshot.h"

// Global context instance definition
SimulationContext g_ctx;

int parseArguments(int argc, char *argv[])
{
    int num_electrons = 1;
    if (argc > 1)
    {
        try
        {
            num_electrons = std::stoi(argv[1]);
            if (num_electrons <= 0)
            {
                std::cerr << "Number of electrons must be positive. Using default of 1." << std::endl;
                num_electrons = 1;
            }
        }
        catch (const std::exception &e)
        {
            std::cerr << "Invalid number of electrons. Using default of 1. Error: " << e.what() << std::endl;
            num_electrons = 1;
        }
    }
    return num_electrons;
}

int main(int argc, char *argv[])
{
    constexpr int DEFAULT_WINDOW_WIDTH = 1440;
    constexpr int DEFAULT_WINDOW_HEIGHT = 1080;
    constexpr long TIMER_INTERVAL_MS = 16;

    int num_electrons = parseArguments(argc, argv);
    initializeParticles(g_ctx, num_electrons);

    vtkNew<vtkRenderer> renderer;
    vtkNew<vtkRenderWindow> renWin;
    renWin->AddRenderer(renderer);
    renWin->SetWindowName("Atom Simulation");

    renWin->SetSize(DEFAULT_WINDOW_WIDTH, DEFAULT_WINDOW_HEIGHT);
    loadWindowGeometry(renWin.Get());

    vtkNew<vtkRenderWindowInteractor> interactor;
    interactor->SetRenderWindow(renWin);

    vtkNew<KeyPressInteractorStyle> style;
    style->SetContext(&g_ctx);
    interactor->SetInteractorStyle(style);

    SetupScene(renderer, g_ctx);
    SetupUI(renderer, interactor, g_ctx);
    SetupCamera(renderer, g_ctx);

    g_ctx.start_time = std::chrono::steady_clock::now();
    std::thread sim_thread(physics_calc_thread, &g_ctx);

    vtkNew<vtkTimerLog> timer_log;
    g_ctx.renderer = renderer;
    g_ctx.render_window = renWin.Get();
    g_ctx.timer_log = timer_log;
    g_ctx.last_fps_update_time = std::chrono::steady_clock::now();
    g_ctx.last_screenshot_time = std::chrono::steady_clock::now();

    vtkNew<vtkCallbackCommand> timerCallback;
    timerCallback->SetClientData(&g_ctx);
    timerCallback->SetCallback(vtkTimerCallback);
    interactor->AddObserver(vtkCommand::TimerEvent, timerCallback);
    interactor->CreateRepeatingTimer(TIMER_INTERVAL_MS);

    interactor->Initialize();
    interactor->Start();

    // Save final screenshot before exit
    saveScreenshot(renWin.Get(), "final");

    saveWindowGeometry(renWin.Get());

    g_ctx.run_physics_calc_thread = false;
    if (sim_thread.joinable())
    {
        sim_thread.join();
    }

    return EXIT_SUCCESS;
}
