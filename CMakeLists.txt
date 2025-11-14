set(CMAKE_EXPORT_COMPILE_COMMANDS ON)
cmake_minimum_required(VERSION 3.12)
project(AtomSimulation)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Find VTK installation
find_package(VTK REQUIRED)

# Modern VTK doesn't use VTK_USE_FILE
if(VTK_VERSION VERSION_LESS "8.90.0")
  include(${VTK_USE_FILE})
endif()

add_executable(AtomSimulation
  main.cpp
  CreateParticles.cpp
  Physics.cpp
  LogPhysics.cpp
  Rendering.cpp
  Hud.cpp
  Tail.cpp
  InteractorStyle.cpp
  RenderLoop.cpp
  ActorFactory.cpp
  SaveWindowGeometry.cpp
  Screenshot.cpp
  IOManager.cpp
  PBOScreenshotCapture.cpp
)

# Modern VTK linking
if(VTK_VERSION VERSION_LESS "8.90.0")
  target_link_libraries(AtomSimulation PRIVATE ${VTK_LIBRARIES})
else()
  target_link_libraries(AtomSimulation PRIVATE ${VTK_LIBRARIES})
  # VTK 9+ automatically handles include directories
  vtk_module_autoinit(
    TARGETS AtomSimulation
    MODULES ${VTK_LIBRARIES}
  )
endif()

# Needed for std::thread
find_package(Threads REQUIRED)
target_link_libraries(AtomSimulation PRIVATE Threads::Threads)

# Add compiler flags for better debugging
target_compile_options(AtomSimulation PRIVATE -Wall -Wextra)

# Print VTK info for debugging
message(STATUS "VTK version: ${VTK_VERSION}")
message(STATUS "VTK libraries: ${VTK_LIBRARIES}")
message(STATUS "VTK include dirs: ${VTK_INCLUDE_DIRS}")
