#pragma once

#include <vtkSmartPointer.h>
#include <array>
#include <cstddef>

class vtkRenderWindow;
class vtkImageData;

// Forward declarations for OpenGL types to avoid including GL headers in header
using GLuint = unsigned int;
using GLsizei = int;
using GLsync = struct __GLsync*;

/**
 * Asynchronous screenshot capture using OpenGL Pixel Buffer Objects (PBOs).
 *
 * This class implements a triple-buffering strategy with PBOs to capture
 * screenshots without blocking the main render thread:
 * - PBO 0: Currently being written by GPU (async DMA from framebuffer)
 * - PBO 1: Transfer in progress from previous frame
 * - PBO 2: Ready to read (transfer completed 2+ frames ago)
 *
 * Usage:
 *   1. Create instance with window dimensions
 *   2. Call initiateCapture() to start async transfer from framebuffer
 *   3. Call tryRetrieveCompletedCapture() 2+ frames later to get result
 */
class PBOScreenshotCapture
{
public:
    /**
     * Constructor
     * @param width Window width in pixels
     * @param height Window height in pixels
     */
    PBOScreenshotCapture(int width, int height);

    /**
     * Destructor - cleans up OpenGL resources
     */
    ~PBOScreenshotCapture();

    /**
     * Initiates an asynchronous screenshot capture.
     * Returns immediately without blocking while GPU performs DMA transfer.
     *
     * @param renWin VTK render window to capture from
     */
    void initiateCapture(vtkRenderWindow* renWin);

    /**
     * Attempts to retrieve a completed screenshot capture.
     * Non-blocking: returns nullptr if no capture is ready yet.
     *
     * @return vtkImageData containing RGB image, or nullptr if not ready
     */
    vtkSmartPointer<vtkImageData> tryRetrieveCompletedCapture();

    /**
     * Updates window dimensions (e.g., if window was resized).
     * Recreates PBO buffers with new size.
     *
     * @param width New window width in pixels
     * @param height New window height in pixels
     */
    void updateDimensions(int width, int height);

    /**
     * Returns true if PBO capture is properly initialized
     */
    bool isInitialized() const { return initialized; }

private:
    void initializePBOs();
    void cleanupPBOs();
    void makeContextCurrent(vtkRenderWindow* renWin);

    static constexpr int NUM_PBOS = 3;  // Triple buffering

    int width;
    int height;
    size_t buffer_size;  // width * height * 3 (RGB)
    bool initialized;

    std::array<GLuint, NUM_PBOS> pbo_ids;
    std::array<GLsync, NUM_PBOS> fence_syncs;
    int current_pbo_index;
    int frames_since_init;  // Track frames to ensure 2-frame delay before first read
};
