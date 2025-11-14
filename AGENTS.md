# Repository Guidelines

## Project Structure & Module Organization
Code lives at repo root, with paired `.cpp/.h` modules for each subsystem. `main.cpp` wires together particle creation, physics worker startup, and the VTK render loop. Simulation math is centralized in `Physics.cpp` and `Constants.h`, while shared data lives in `Types.h` and vector helpers in `Vector.h`. Visualization components are split into `Rendering.cpp`, `ActorFactory.cpp`, `Tail.cpp`, `Hud.cpp`, and `InteractorStyle.cpp`; `RenderLoop.cpp` manages timers and logging. Generated binaries and intermediate files belong in `build/`, distributable artifacts can land in `release/`, and runtime logs are emitted into `logs/`. See `arch-diagram.png` and `magnetic-forces-analysis.md` for deeper architectural context.

## Build, Test, and Development Commands
- `cmake -S . -B build -DVTK_DIR=/path/to/vtk`: configure a CMake 3.12+ build against the installed VTK and a C++17 compiler.
- `cmake --build build -j8`: compile all targets; set `-G Ninja` during configure if you prefer Ninja.
- `./build/AtomSimulation 4`: run with four electrons (and four protons). Omit the argument to use the default single-pair setup.
- `cmake --build build --target install -- DESTDIR=release`: stage release artifacts into `release/` for packaging or sharing.

## Coding Style & Naming Conventions
Follow the existing two-space indentation and wrap statements at ~120 columns. Classes and structs use `PascalCase`, core helpers use `camelCase`, and constants/macros stay in `UPPER_SNAKE_CASE` (see `Constants.h`). Keep headers minimal, prefer `constexpr`, `std::array`, and `std::atomic` as seen in `Physics.cpp`. Use `Vec3` from `Vector.h` for vector math, and extend `Particle`/`SimContext` fields rather than introducing parallel globals. When touching rendering code, update both the logic (`*.cpp`) and UI text in `Hud.cpp`.

## Testing Guidelines
No automated suite ships today, so rely on deterministic repro runs: start with `./build/AtomSimulation 1`, enable HUD stats, and monitor `logs/physics-*.log` for energy spikes. When changing force math, capture before/after screenshots via `PBOScreenshotCapture` or log dumps to demonstrate stability. If you add CTest-based coverage later, place sources under `tests/` and expose them via `add_test` so `ctest --test-dir build` remains the single entry point.

## Commit & Pull Request Guidelines
Commits in this repo favor short, imperative subjects (e.g., `Add periodic particle labels`). Mirror that style, keep bodies focused on “what/why,” and group unrelated ideas into separate commits. Pull requests should summarize the scenario, list key commands used for validation, attach screenshots or logs highlighting visual or physics changes, and link any tracking issues. Call out required configuration (VTK version, GPU quirks) so reviewers can replay your setup quickly.
