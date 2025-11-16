# Atom Simulation Project

This project is a 3D physics simulation of atomic particles (electrons and protons) interacting through electromagnetic forces. It uses VTK (Visualization Toolkit) for rendering and visualization, and implements both Coulomb and magnetic dipole-dipole interactions between particles.

## Project Structure

### Main Application Files

- **main.cpp**: Entry point of the application. Handles command-line arguments, initializes the simulation context, sets up the VTK rendering pipeline, creates the physics calculation thread, and manages the main simulation loop.

- **CMakeLists.txt**: CMake build configuration file that defines the project structure, required libraries (VTK), compiler flags, and build settings.

### Physics and Simulation Core

- **Physics.cpp**: Contains the core physics calculation logic including:
  - Coulomb force calculations between charged particles
  - Magnetic dipole-dipole force calculations
  - Particle dynamics and motion integration
  - Energy clamping to prevent particles from escaping
  - Logging and debugging functionality for magnetic force fluctuations
  - Time-stepping and simulation control

- **Physics.h**: Header file declaring the physics-related functions:
  - `calculateTotalElectronEnergy()`: Calculates total energy of electrons
  - `logParticleState()`: Logs particle state information
  - `physics_calc_thread()`: Main physics calculation thread function

- **CreateParticles.cpp**: Handles particle initialization and creation:
  - Creates electron and proton particles with appropriate properties
  - Sets up particle positions, charges, masses, and magnetic moments
  - Initializes particle actors for visualization
  - Manages particle color assignment and force visualization

- **CreateParticles.h**: Header file declaring particle creation functions:
  - `initializeParticles()`: Initializes particles in the simulation context

### Rendering and Visualization

- **Rendering.cpp**: Manages the 3D rendering aspects:
  - Updates particle actor positions and properties in the scene
  - Handles force line visualization for different force types
  - Sets up the 3D scene with axes and background
  - Configures camera settings for optimal viewing

- **Rendering.h**: Header file declaring rendering functions:
  - `updateParticleActors()`: Updates particle positions and visual properties
  - `SetupScene()`: Sets up the 3D scene with actors
  - `SetupCamera()`: Configures camera settings

- **ActorFactory.cpp**: Creates VTK actors for visualization:
  - Creates particle actors with appropriate geometry and appearance
  - Creates force visualization lines
  - Handles particle tagging for interaction handling

- **ActorFactory.h**: Header file declaring actor factory functions:
  - `createParticleActor()`: Creates particle actors with specified properties
  - `createForceLineActor()`: Creates force visualization lines
  - `TagParticleIndex()` / `ReadParticleIndex()`: Functions for tagging and reading particle indices

- **Tail.cpp**: Manages particle tail visualization:
  - Creates and updates particle trails
  - Handles tail length and opacity management

- **Tail.h**: Header file declaring tail functions:
  - `updateParticleTails()`: Updates particle tail visualization

### User Interface and Interaction

- **Hud.cpp**: Handles Heads-Up Display (HUD) elements:
  - Creates and manages on-screen text elements (FPS, time step, controls)
  - Updates UI elements during simulation

- **Hud.h**: Header file declaring HUD functions:
  - `SetupUI()`: Sets up UI elements
  - `updateUI()`: Updates UI elements

- **InteractorStyle.cpp**: Implements custom interaction handling:
  - Mouse movement handling for particle hover information
  - Keyboard controls for simulation interaction
  - Particle redirection and velocity control

- **InteractorStyle.h**: Header file declaring interactor style functions:
  - `KeyPressInteractorStyle`: Custom interactor style class
  - `OnMouseMove()`: Mouse movement event handler
  - `OnKeyPress()`: Keyboard press event handler

### Simulation Control and Utilities

- **RenderLoop.cpp**: Manages the rendering loop and periodic logging:
  - Handles periodic logging of particle states
  - Manages dynamic logging intervals based on particle proximity
  - Implements the VTK timer callback function

- **RenderLoop.h**: Header file declaring render loop functions:
  - `handlePeriodicLogging()`: Handles periodic logging logic
  - `vtkTimerCallback()`: VTK timer callback function

- **SaveWindowGeometry.cpp**: Saves and loads window geometry settings:
  - Saves window position and size when closing
  - Loads window position and size on startup

- **SaveWindowGeometry.h**: Header file declaring window geometry functions:
  - `saveWindowGeometry()`: Saves window geometry
  - `loadWindowGeometry()`: Loads window geometry

### Supporting Headers

- **Particles.h**: Defines particle data structures:
  - `ParticleType`: Enum for particle types (ELECTRON, PROTON)
  - `Particle`: Structure representing individual particles with physical properties, VTK actors, and logging flags

- **SimContext.h**: Defines simulation-wide state:
  - `SimContext`: Structure containing the entire simulation state including threading flags, VTK UI state, and camera state
  - Global context declaration

- **Vector.h**: Provides vector math utilities:
  - Defines Vec3 as a 3D vector type
  - Implements vector arithmetic operations
  - Provides utility functions for vector operations

- **Constants.h**: Defines physical and simulation constants:
  - Physical constants (electron charge, masses, Coulomb constant, etc.)
  - Simulation parameters (time steps, logging thresholds, etc.)
  - Compile-time configuration options

## Threading Architecture

The simulation uses a **3-thread architecture** for optimal performance and responsiveness:

### 1. Main/Render Thread
- Runs the VTK event loop at ~60 FPS
- Updates particle visualizations and UI elements
- Handles user interaction (keyboard/mouse)
- Must remain responsive to prevent frame drops

### 2. Physics Thread (`physics_calc_thread`)
- Continuously calculates electromagnetic forces
- Updates particle positions and velocities
- Runs thousands of timesteps per rendered frame
- Must run uninterrupted for accurate simulation timing

### 3. IO Thread (managed by `IOManager`)
- Handles all file I/O operations asynchronously
- Writes interval logs and detailed physics logs
- Saves periodic screenshots to disk
- Prevents slow disk operations from blocking render or physics threads

### Thread Communication

**Logging Flow:**
```
Render thread → request_periodic_logging() → IOManager notifies IO thread
                                                         ↓
IO thread       ← wakes up ← intervalLogging() ← writes to log files
```

**Physics-to-Log Flow:**
```
Physics thread → logRingClampEvent() → writeAllParticleLog() (mutex protected)
                                                         ↓
                                              interval log file
```

### Thread Safety

Critical sections use mutexes to prevent race conditions:
- `writeAllParticleLog()`: Protected by mutex (called from both IO thread and physics thread)
- IOManager uses condition variables for producer-consumer pattern
- SimContext uses `std::atomic` for lock-free communication between threads

Without the IO thread, file writes (10-50ms) would block either rendering (causing stuttering) or physics (causing timing errors). The async architecture keeps both threads running smoothly.

## Key Features

1. **Electromagnetic Force Simulation**: Models both Coulomb forces (electric) and magnetic dipole-dipole forces
2. **3D Visualization**: Uses VTK for 3D rendering with particle trails and force visualization
3. **Interactive Controls**: Keyboard controls for particle manipulation and simulation parameters
4. **Dynamic Logging**: Periodic logging of particle states with adjustable intervals
5. **Energy Conservation**: Implements energy clamping to prevent particles from escaping
6. **Performance Optimized**: Uses LOD (Level of Detail) actors and efficient rendering

### Force Line Legend

- **Red** (`0.95, 0.35, 0.35`): Electric force contribution from electrons
- **Blue** (`0.25, 0.55, 0.95`): Electric force contribution from protons
- **Lime Green** (`0.35, 0.95, 0.35`): Total electric (Coulomb) force acting on the particle
- **White** (`0.95, 0.95, 0.95`): Net force, combining electric, magnetic and Lorentz terms if enabled
- **Golden Yellow** (`0.95, 0.85, 0.25`): Magnetic dipole-dipole contribution

## Building and Running

To build and run this project, you'll need:

- CMake 3.12 or higher
- VTK (Visualization Toolkit) library
- C++17 compatible compiler

Build instructions:

```bash
mkdir build
cd build
cmake ..
make
./AtomSimulation [number_of_electrons]
```

The simulation will run with the specified number of electrons (default is 1) and an equal number of protons.

NOTE: OpenMP Parallelization Experiment (Removed)

An attempt was made to parallelize the force calculation loop using OpenMP with
thread-local force accumulators to avoid race conditions. The implementation was
technically correct but resulted in 5-6x performance degradation for typical
simulation sizes (2-16 particles).

Root cause: For small particle counts (N < 100), the number of pair interactions
is too small to justify OpenMP overhead:

- Thread fork/join barriers every timestep (~1-5 microseconds each)
- Synchronization overhead during array zeroing and reduction phases
- Cache coherency overhead from multiple threads
- Dynamic scheduling overhead

With only ~28 pair interactions for 8 particles and millions of timesteps per
second, the overhead completely dominated the computation time.

Parallelization might be beneficial for N > 100 particles where O(N²) pair
calculations could justify the overhead, but atomic-scale simulations (the primary
use case) have far fewer particles. Serial execution is significantly faster.

If parallelization is needed in the future, consider:

- GPU/CUDA for very large N (1000+ particles)
- Particle count threshold before enabling OpenMP
- Spatial domain decomposition to reduce synchronization

## Transcription RAG Helper

A lightweight retrieval-augmented lookup tool lives in `transcription_rag.py`. It chunks
local transcription files (defaults to `*.txt` in the current directory) with a sliding
window, builds TF-IDF vectors, and surfaces the most relevant snippets for a question.

Typical usage:

```bash
# Ask a single question against Markdown transcripts stored in the repo root
python transcription_rag.py --patterns "*.md" --ask "When is energy clamped?"

# Interactive mode over `transcriptions/*.txt` recursively, showing the retrieved chunks
python transcription_rag.py -d transcriptions -p "*.txt" --recursive --interactive --show-contexts
```

Key flags:

- `-d/--directory`: folder that contains the transcription files (default: `.`)
- `-p/--patterns`: one or more glob patterns to match files
- `--chunk-size` and `--chunk-overlap`: control chunking granularity
- `--top-k`: number of chunks returned per query (default: 3)
- `--interactive`: start a REPL-style Q&A loop; use `--ask` for a single question
- `--show-contexts`: print the supporting transcript excerpts after each answer

The script prints a synthesized answer plus the supporting contexts (when requested),
making it easy to feed the snippets into another LLM for full RAG workflows.
