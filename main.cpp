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

// Global context instance definition
SimulationContext g_ctx;

struct CommandLineArgs
{
    int num_electrons = 1;
    bool use_parallel = false;  // DEFAULT: Disable parallel force calculation (enable with --parallel)
};

CommandLineArgs parseArguments(int argc, char *argv[])
{
    CommandLineArgs args;

    for (int i = 1; i < argc; ++i)
    {
        std::string arg = argv[i];

        if (arg == "--parallel" || arg == "-p")
        {
            args.use_parallel = true;
        }
        else if (arg == "--no-parallel" || arg == "-P")
        {
            args.use_parallel = false;
        }
        else if (arg == "--help" || arg == "-h")
        {
            std::cout << "Usage: " << argv[0] << " [num_electrons] [--parallel|-p] [--no-parallel|-P]" << std::endl;
            std::cout << "  num_electrons: Number of electrons to simulate (default: 1)" << std::endl;
            std::cout << "  --parallel, -p: Enable parallel force calculation" << std::endl;
            std::cout << "  --no-parallel, -P: Force sequential force calculation" << std::endl;
            exit(0);
        }
        else
        {
            // Try to parse as number of electrons
            try
            {
                args.num_electrons = std::stoi(arg);
                if (args.num_electrons <= 0)
                {
                    std::cerr << "Number of electrons must be positive. Using default of 1." << std::endl;
                    args.num_electrons = 1;
                }
            }
            catch (const std::exception &e)
            {
                std::cerr << "Unknown argument or invalid number: " << arg << ". Ignoring." << std::endl;
            }
        }
    }

    return args;
}

int main(int argc, char *argv[])
{
    constexpr int DEFAULT_WINDOW_WIDTH = 1440;
    constexpr int DEFAULT_WINDOW_HEIGHT = 1080;
    constexpr long TIMER_INTERVAL_MS = 16;

    CommandLineArgs args = parseArguments(argc, argv);

    g_ctx.use_parallel_force_calc = args.use_parallel;
    if (args.use_parallel)
    {
        std::cout << "Parallel force calculation enabled" << std::endl;
    }
    else
    {
        std::cout << "Parallel force calculation disabled" << std::endl;
    }

    initializeParticles(g_ctx, args.num_electrons);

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
    g_ctx.timer_log = timer_log;
    g_ctx.last_fps_update_time = std::chrono::steady_clock::now();

    vtkNew<vtkCallbackCommand> timerCallback;
    timerCallback->SetClientData(&g_ctx);
    timerCallback->SetCallback(vtkTimerCallback);
    interactor->AddObserver(vtkCommand::TimerEvent, timerCallback);
    interactor->CreateRepeatingTimer(TIMER_INTERVAL_MS);

    interactor->Initialize();
    interactor->Start();

    saveWindowGeometry(renWin.Get());

    g_ctx.run_physics_calc_thread = false;
    if (sim_thread.joinable())
    {
        sim_thread.join();
    }

    return EXIT_SUCCESS;
}
