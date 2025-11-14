/*
  IOManager's purpose is to offload slow I/O operations to a separate thread so they don't block the critical rendering and physics threads.

  Thread Architecture: 3 threads running concurrently:

  1. Main/Render thread:
    - VTK rendering loop (~60 FPS)
    - UI updates, user interaction
    - Needs to be fast and responsive
  2. Physics thread (physics_calc_thread):
    - Continuous force calculations
    - Position/velocity updates
    - Running thousands of timesteps per frame
    - Needs to be uninterrupted for accuracy
  3. IO thread (IOManager):
    - File logging (writes to logs/interval-*.log, logs/detailed-*.log, etc.)
    - Screenshot saving (writes PNG files)
    - These operations are slow (disk I/O can take milliseconds)

  Why IOManager Exists

  Without IOManager (if logging happened in render or physics thread):
  - File writes block the thread for 10-50+ ms
  - In render thread → frame drops, stuttering visualization
  - In physics thread → simulation slowdown, timing errors

  With IOManager:
  - ✅ Render thread stays at 60 FPS (smooth visualization)
  - ✅ Physics thread runs uninterrupted (accurate simulation)
  - ✅ Logging happens asynchronously in background
  - ✅ Uses condition variable (cv.wait) so IO thread sleeps when idle (no CPU waste)

  How It Works

  Render Thread:  request_periodic_logging() → notify IOManager → continues rendering
                                                   ↓
  IO Thread:                              wakes up → writes log → sleeps

  It is a producer-consumer pattern where render/physics threads produce work requests, and IOManager consumes them asynchronously.

  IOManager keeps simulation smooth by preventing disk I/O from blocking rendering.
*/
#include "IOManager.h"

#include <vtkImageData.h>

#include <iostream>

#include "LogPhysics.h"
#include "Physics.h"
#include "RenderLoop.h"
#include "Screenshot.h"

IOManager::IOManager(SimContext& context, vtkRenderWindow* renderWindow) : ctx(context), renWin(renderWindow) {
  io_thread = std::thread(&IOManager::run, this);
}

IOManager::~IOManager() { stop(); }

// Called by render/physics threads to request background logging
// Lock protects: logging_requested flag (shared between threads)
// WITHOUT LOCK: Data race - render thread could write logging_requested=true
// while IO thread reads it, causing undefined behavior (torn reads/writes)
void IOManager::request_periodic_logging() {
  {
    std::unique_lock<std::mutex> lock(mtx);
    logging_requested = true;  // Protected write
  }  // Lock released before notify (prevents thundering herd)
  work_signal.notify_one();  // Wake IO thread
}

// Called by render thread to request background screenshot save
// Lock protects: screenshot_data pointer (shared between threads)
// WITHOUT LOCK: Pointer could be corrupted (torn write on some architectures),
// or render thread could overwrite pointer while IO thread is reading it,
// causing use-after-free or double-free
void IOManager::request_periodic_screenshot(vtkImageData* imageData) {
  {
    std::unique_lock<std::mutex> lock(mtx);
    screenshot_data = imageData;  // Protected pointer write
  }  // Lock released before notify
  work_signal.notify_one();  // Wake IO thread
}

// Generic wakeup for IO thread (e.g., to check atomic flags in ctx)
// No lock needed here - notify_one() is thread-safe
// This is used when work is signaled via atomics in SimContext
void IOManager::notify() {
  work_signal.notify_one();
}

// Called by main thread during shutdown
// Lock protects: running flag (checked by IO thread in wait predicate)
// WITHOUT LOCK: IO thread might miss running=false if it's between checking
// the predicate and going to sleep, causing deadlock (thread never wakes up)
void IOManager::stop() {
  {
    std::unique_lock<std::mutex> lock(mtx);
    running = false;  // Signal IO thread to exit
  }  // Must release lock before notify
  work_signal.notify_one();  // Wake IO thread so it sees running=false
  if (io_thread.joinable()) {
    io_thread.join();  // Wait for IO thread to finish
  }
}

// IO thread main loop - sleeps until work is available
// Lock usage breakdown:
//
// 1. work_signal.wait(lock, predicate):
//    - Atomically releases lock and sleeps
//    - Wakes when notify_one() called AND predicate returns true
//    - Atomically re-acquires lock before returning
//    - Prevents "lost wakeup" race: if notify happened without lock,
//      thread could miss it between checking condition and sleeping
//
// 2. Reading/writing logging_requested, screenshot_data:
//    - Lock held while accessing these (set by other threads)
//    - Ensures no data races
//
// 3. Lock held during work execution:
//    - KEEPS lock during intervalLogging() and saveScreenshotFromImageData()
//    - This is INTENTIONAL - prevents request queue from growing while processing
//    - If lock was released during work: producer threads could pile up requests
//      faster than IO thread processes them, causing unbounded queue growth
//    - Tradeoff: Producers briefly block during request, but this is acceptable
//      because requests are rare (once per second for logging)
//
// WITHOUT LOCKS AT ALL:
// - Data races on logging_requested, screenshot_data (undefined behavior)
// - Lost wakeups: work_signal.wait() could sleep forever if notify arrives before wait
// - No synchronization: IO thread might see stale/torn values of flags
// - Screenshot pointer corruption could cause crashes
// - Race on running flag could prevent clean shutdown (deadlock)
void IOManager::run() {
  while (running) {
    std::unique_lock<std::mutex> lock(mtx);  // Acquire lock

    // Wait until work available or shutdown requested
    // Lock is atomically released during sleep, re-acquired on wakeup
    work_signal.wait(lock, [this] {
      return !running || logging_requested || screenshot_data != nullptr || ctx.request_interval_log.load();
    });

    if (!running) {
      break;  // Clean shutdown
    }

    // Process logging requests (LOCK STILL HELD - prevents request pileup)
    if (logging_requested || ctx.request_interval_log.load()) {
      intervalLogging(ctx, ctx.current_log_interval_ms.load());
      logging_requested = false;  // Clear flag
      ctx.request_interval_log.store(false);
    }

    // Process screenshot requests (LOCK STILL HELD)
    if (screenshot_data) {
      saveScreenshotFromImageData(screenshot_data, ctx);
      screenshot_data = nullptr;  // Clear pointer
    }

    // Lock released at end of scope, loop repeats
  }
}
