#include "PBOScreenshotCapture.h"

#include <vtkRenderWindow.h>
#include <vtkOpenGLRenderWindow.h>
#include <vtkImageData.h>
#include <vtkNew.h>

// VTK 9+ uses glad instead of GLEW for OpenGL loading
#include <vtk_glad.h>

#include <iostream>
#include <cstring>

PBOScreenshotCapture::PBOScreenshotCapture(int w, int h)
    : width(w),
      height(h),
      buffer_size(0),
      initialized(false),
      current_pbo_index(0),
      frames_since_init(0)
{
    pbo_ids.fill(0);
    fence_syncs.fill(nullptr);

    if (width > 0 && height > 0)
    {
        buffer_size = width * height * 3;  // RGB
        initializePBOs();
    }
}

PBOScreenshotCapture::~PBOScreenshotCapture()
{
    cleanupPBOs();
}

void PBOScreenshotCapture::makeContextCurrent(vtkRenderWindow* renWin)
{
    if (renWin)
    {
        // Ensure OpenGL context is current before GL calls
        vtkOpenGLRenderWindow* glWin = vtkOpenGLRenderWindow::SafeDownCast(renWin);
        if (glWin)
        {
            glWin->MakeCurrent();
        }
    }
}

void PBOScreenshotCapture::initializePBOs()
{
    if (buffer_size == 0)
    {
        std::cerr << "PBOScreenshotCapture: Cannot initialize with zero buffer size" << std::endl;
        return;
    }

    // Generate PBO objects
    glGenBuffers(NUM_PBOS, pbo_ids.data());

    // Allocate memory for each PBO
    for (int i = 0; i < NUM_PBOS; ++i)
    {
        glBindBuffer(GL_PIXEL_PACK_BUFFER, pbo_ids[i]);

        // GL_STREAM_READ: Data written by GPU, read by CPU, used only a few times
        glBufferData(GL_PIXEL_PACK_BUFFER, buffer_size, nullptr, GL_STREAM_READ);
    }

    // Unbind
    glBindBuffer(GL_PIXEL_PACK_BUFFER, 0);

    // Check for OpenGL errors
    GLenum err = glGetError();
    if (err != GL_NO_ERROR)
    {
        std::cerr << "PBOScreenshotCapture: OpenGL error during PBO initialization: 0x"
                  << std::hex << err << std::dec << std::endl;
        cleanupPBOs();
        return;
    }

    initialized = true;
    std::cout << "PBOScreenshotCapture: Initialized " << NUM_PBOS << " PBOs ("
              << width << "x" << height << ", " << buffer_size << " bytes each)" << std::endl;
}

void PBOScreenshotCapture::cleanupPBOs()
{
    if (pbo_ids[0] != 0)
    {
        // Delete any pending fence syncs
        for (int i = 0; i < NUM_PBOS; ++i)
        {
            if (fence_syncs[i] != nullptr)
            {
                glDeleteSync(fence_syncs[i]);
                fence_syncs[i] = nullptr;
            }
        }

        // Delete PBO objects
        glDeleteBuffers(NUM_PBOS, pbo_ids.data());
        pbo_ids.fill(0);
    }

    initialized = false;
}

void PBOScreenshotCapture::updateDimensions(int w, int h)
{
    if (w == width && h == height)
    {
        return;  // No change
    }

    cleanupPBOs();

    width = w;
    height = h;
    buffer_size = width * height * 3;
    current_pbo_index = 0;
    frames_since_init = 0;

    initializePBOs();
}

void PBOScreenshotCapture::initiateCapture(vtkRenderWindow* renWin)
{
    if (!initialized || !renWin)
    {
        return;
    }

    makeContextCurrent(renWin);

    // Verify dimensions haven't changed
    int* size = renWin->GetSize();
    if (size[0] != width || size[1] != height)
    {
        updateDimensions(size[0], size[1]);
    }

    // Rotate to next PBO in ring buffer
    current_pbo_index = (current_pbo_index + 1) % NUM_PBOS;
    int pbo_idx = current_pbo_index;

    // Delete old fence if it exists
    if (fence_syncs[pbo_idx] != nullptr)
    {
        glDeleteSync(fence_syncs[pbo_idx]);
        fence_syncs[pbo_idx] = nullptr;
    }

    // Bind PBO for pixel pack operations
    glBindBuffer(GL_PIXEL_PACK_BUFFER, pbo_ids[pbo_idx]);

    // Initiate asynchronous DMA transfer from framebuffer to PBO
    // This returns immediately while GPU performs transfer in background
    // Reading from back buffer (front=0) after render but before swap
    GLint previous_pack_alignment = 0;
    glGetIntegerv(GL_PACK_ALIGNMENT, &previous_pack_alignment);
    glPixelStorei(GL_PACK_ALIGNMENT, 1);
    glReadPixels(0, 0, width, height, GL_RGB, GL_UNSIGNED_BYTE, nullptr);
    glPixelStorei(GL_PACK_ALIGNMENT, previous_pack_alignment);

    // Unbind PBO
    glBindBuffer(GL_PIXEL_PACK_BUFFER, 0);

    // Insert fence sync to track when GPU finishes the transfer
    fence_syncs[pbo_idx] = glFenceSync(GL_SYNC_GPU_COMMANDS_COMPLETE, 0);

    frames_since_init++;

    // Check for errors
    GLenum err = glGetError();
    if (err != GL_NO_ERROR)
    {
        std::cerr << "PBOScreenshotCapture: OpenGL error during capture initiation: 0x"
                  << std::hex << err << std::dec << std::endl;
    }
}

vtkSmartPointer<vtkImageData> PBOScreenshotCapture::tryRetrieveCompletedCapture()
{
    if (!initialized)
    {
        return nullptr;
    }

    // Need at least 2 frames after init before any capture can be complete
    // (frame 0: initiate, frame 1: DMA in progress, frame 2: can read)
    if (frames_since_init < NUM_PBOS)
    {
        return nullptr;
    }

    // Check the "oldest" PBO in the ring buffer (2 frames behind current)
    int read_pbo_index = (current_pbo_index + 1) % NUM_PBOS;

    // Check if fence is signaled (transfer complete)
    GLsync fence = fence_syncs[read_pbo_index];
    if (fence == nullptr)
    {
        return nullptr;  // No pending capture in this slot
    }

    // Non-blocking check: is the fence signaled?
    GLenum result = glClientWaitSync(fence, 0, 0);  // timeout=0 for non-blocking

    if (result == GL_ALREADY_SIGNALED || result == GL_CONDITION_SATISFIED)
    {
        // Transfer is complete! Read the data from PBO

        // Delete the fence (no longer needed)
        glDeleteSync(fence);
        fence_syncs[read_pbo_index] = nullptr;

        // Bind PBO to read from it
        glBindBuffer(GL_PIXEL_PACK_BUFFER, pbo_ids[read_pbo_index]);

        // Map PBO memory to CPU address space
        void* pbo_data = glMapBuffer(GL_PIXEL_PACK_BUFFER, GL_READ_ONLY);

        if (pbo_data == nullptr)
        {
            std::cerr << "PBOScreenshotCapture: Failed to map PBO buffer" << std::endl;
            glBindBuffer(GL_PIXEL_PACK_BUFFER, 0);
            return nullptr;
        }

        // Create vtkImageData and copy pixel data
        vtkNew<vtkImageData> imageData;
        imageData->SetDimensions(width, height, 1);
        imageData->AllocateScalars(VTK_UNSIGNED_CHAR, 3);  // RGB

        unsigned char* vtk_pixels = static_cast<unsigned char*>(imageData->GetScalarPointer());
        const unsigned char* gl_pixels = static_cast<const unsigned char*>(pbo_data);

        // Copy directly without flipping - vtkImageData/vtkPNGWriter handle orientation internally
        std::memcpy(vtk_pixels, gl_pixels, width * height * 3);

        // Unmap and unbind PBO
        glUnmapBuffer(GL_PIXEL_PACK_BUFFER);
        glBindBuffer(GL_PIXEL_PACK_BUFFER, 0);

        // Check for errors
        GLenum err = glGetError();
        if (err != GL_NO_ERROR)
        {
            std::cerr << "PBOScreenshotCapture: OpenGL error during retrieve: 0x"
                      << std::hex << err << std::dec << std::endl;
        }

        return imageData;
    }
    else if (result == GL_TIMEOUT_EXPIRED || result == GL_WAIT_FAILED)
    {
        // Transfer not complete yet, or error occurred
        if (result == GL_WAIT_FAILED)
        {
            std::cerr << "PBOScreenshotCapture: glClientWaitSync failed" << std::endl;
        }
        return nullptr;
    }

    return nullptr;
}
