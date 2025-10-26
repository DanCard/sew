
#include "IOManager.h"
#include "Physics.h"
#include "Screenshot.h"
#include "RenderLoop.h"
#include <vtkImageData.h>

#include <iostream>

IOManager::IOManager(SimulationContext& context, vtkRenderWindow* renderWindow)
    : ctx(context), renWin(renderWindow) {
    io_thread = std::thread(&IOManager::run, this);
}

IOManager::~IOManager() {
    stop();
}

void IOManager::request_periodic_logging() {
    {
        std::unique_lock<std::mutex> lock(mtx);
        logging_requested = true;
    }
    cv.notify_one();
}

void IOManager::request_periodic_screenshot(vtkImageData* imageData) {
    {
        std::unique_lock<std::mutex> lock(mtx);
        screenshot_data = imageData;
    }
    cv.notify_one();
}

void IOManager::stop() {
    {
        std::unique_lock<std::mutex> lock(mtx);
        running = false;
    }
    cv.notify_one();
    if (io_thread.joinable()) {
        io_thread.join();
    }
}

void IOManager::run() {
    while (running) {
        std::unique_lock<std::mutex> lock(mtx);
        cv.wait(lock, [this] { return !running || logging_requested || screenshot_data != nullptr; });

        if (!running) {
            break;
        }

        if (logging_requested) {
            logParticleState(ctx, ctx.current_log_interval_ms.load()); 
            logging_requested = false;
        }

        if (screenshot_data) {
            saveScreenshotFromImageData(screenshot_data, ctx);
            screenshot_data = nullptr;
        }
    }
}
