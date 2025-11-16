
#ifndef IOMANAGER_H
#define IOMANAGER_H

#include <vtkSmartPointer.h>

#include <condition_variable>
#include <mutex>
#include <thread>

#include "SimContext.h"

class vtkRenderWindow;
class vtkImageData;

// Thread-safe I/O manager that offloads slow disk operations to a background thread
// Prevents file I/O from blocking the render thread (causing frame drops) or
// physics thread (causing timing errors)
//
// Thread safety model:
// - mtx protects all shared state (running, logging_requested, screenshot_data)
// - cv coordinates producer-consumer pattern between caller threads and IO thread
// - ctx uses atomics (no lock needed for ctx.request_interval_log, etc.)
class IOManager {
 public:
  IOManager(SimContext& context, vtkRenderWindow* renderWindow);
  ~IOManager();

  // Request background logging (called by render thread only)
  void request_periodic_logging();

  // Request background screenshot save (called by render thread)
  void request_periodic_screenshot(vtkImageData* imageData);

  // Wake up IO thread to check flags (called by physics thread when setting ctx.request_interval_log)
  void notify();

  // Shutdown IO thread and wait for completion
  void stop();

 private:
  // IO thread main loop (runs in separate thread)
  void run();

  SimContext& ctx;
  vtkRenderWindow* renWin;

  // Threading primitives
  std::thread io_thread;               // Background I/O thread
  std::mutex mtx;                      // Protects all shared state below
  std::condition_variable work_signal; // Signals work availability

  // Shared state (ALL protected by mtx)
  bool running = true;                           // Shutdown flag
  bool logging_requested = false;                // Logging work pending
  vtkSmartPointer<vtkImageData> screenshot_data; // Screenshot work pending (nullptr = none)
};

#endif  // IOMANAGER_H
