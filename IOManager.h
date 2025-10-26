
#ifndef IOMANAGER_H
#define IOMANAGER_H

#include <thread>
#include <mutex>
#include <condition_variable>
#include "Types.h"
#include <vtkSmartPointer.h>

class vtkRenderWindow;
class vtkImageData;

class IOManager {
public:
    IOManager(SimulationContext& context, vtkRenderWindow* renderWindow);
    ~IOManager();

    void request_periodic_logging();
    void request_periodic_screenshot(vtkImageData* imageData);

    void stop();

private:
    void run();

    SimulationContext& ctx;
    vtkRenderWindow* renWin;

    std::thread io_thread;
    std::mutex mtx;
    std::condition_variable cv;
    bool running = true;
    bool logging_requested = false;
    vtkSmartPointer<vtkImageData> screenshot_data;
};

#endif // IOMANAGER_H
