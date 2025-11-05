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
#include <iomanip>
#include <sstream>

#if defined(_WIN32)
#include <direct.h>
#define mkdir_cross_platform(path) _mkdir(path)
#else
#include <sys/stat.h>
#define mkdir_cross_platform(path) mkdir(path, 0755)
#endif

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
#include "IOManager.h"

// Global context instance definition
SimulationContext g_ctx;

int parseArguments(int argc, char *argv[])
{
    int num_electrons = 1;

    for (int i = 1; i < argc; ++i)
    {
        std::string arg(argv[i]);

        if (arg == "--help" || arg == "-h")
        {
            std::cout << "\nUsage: " << argv[0] << " [num_electrons]\n\n"
                      << "Arguments:\n"
                      << "  num_electrons              Number of electrons to simulate (default: 1)\n"
                      << "  --help, -h                 Show this help message\n\n"
                      << "Example:\n"
                      << "  " << argv[0] << " 2         # Simulate 2 electrons\n"
                      << std::endl;
            std::exit(0);
        }
        else
        {
            // Try to parse as number of electrons
            try
            {
                num_electrons = std::stoi(arg);
                if (num_electrons <= 0)
                {
                    std::cerr << "Number of electrons must be positive. Using default of 1." << std::endl;
                    num_electrons = 1;
                }
            }
            catch (const std::exception &e)
            {
                std::cerr << "Unknown argument: " << arg << " (use --help for usage)" << std::endl;
            }
        }
    }

    return num_electrons;
}

int main(int argc, char *argv[])
{
    // Parse command-line arguments
    int num_electrons = parseArguments(argc, argv);

    // --- Create screenshot session directory ---
    auto now = std::chrono::system_clock::now();
    auto time_t_now = std::chrono::system_clock::to_time_t(now);
    std::tm tm_now;
#if defined(_WIN32)
    localtime_s(&tm_now, &time_t_now);
#else
    localtime_r(&time_t_now, &tm_now);
#endif

    std::ostringstream session_dir_ss;
    session_dir_ss << "logs/screenshots/"
                   << std::setfill('0') << std::setw(4) << (tm_now.tm_year + 1900)
                   << std::setfill('0') << std::setw(2) << (tm_now.tm_mon + 1)
                   << std::setfill('0') << std::setw(2) << tm_now.tm_mday << "-"
                   << std::setfill('0') << std::setw(2) << tm_now.tm_hour
                   << std::setfill('0') << std::setw(2) << tm_now.tm_min
                   << std::setfill('0') << std::setw(2) << tm_now.tm_sec;

    mkdir_cross_platform("logs");
    mkdir_cross_platform("logs/screenshots");
    mkdir_cross_platform(session_dir_ss.str().c_str());
    g_ctx.screenshot_session_dir = session_dir_ss.str();
    // -----------------------------------------

    constexpr int DEFAULT_WINDOW_WIDTH = 1440;
    constexpr int DEFAULT_WINDOW_HEIGHT = 1080;
    constexpr long TIMER_INTERVAL_MS = 16;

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

    vtkNew<vtkTimerLog> timer_log;
    g_ctx.renderer = renderer;
    g_ctx.render_window = renWin.Get();

    IOManager io_manager(g_ctx, renWin.Get());
    g_ctx.io_manager = &io_manager;

    g_ctx.timer_log = timer_log;
    g_ctx.last_fps_update_time = std::chrono::steady_clock::now();
    g_ctx.last_screenshot_time = std::chrono::steady_clock::now();

    vtkNew<vtkCallbackCommand> timerCallback;
    timerCallback->SetClientData(&g_ctx);
    timerCallback->SetCallback(vtkTimerCallback);
    interactor->AddObserver(vtkCommand::TimerEvent, timerCallback);
    interactor->CreateRepeatingTimer(TIMER_INTERVAL_MS);

    interactor->Initialize();

    // Start physics thread after VTK is fully initialized to ensure logging is ready
    g_ctx.start_time = std::chrono::steady_clock::now();
    std::thread sim_thread(physics_calc_thread, &g_ctx);

    interactor->Start();

    // Save final screenshot before exit
    saveScreenshot(renWin.Get(), g_ctx);

    saveWindowGeometry(renWin.Get());

    g_ctx.run_physics_calc_thread = false;
    if (sim_thread.joinable())
    {
        sim_thread.join();
    }

    return EXIT_SUCCESS;
}
