cmake_minimum_required(VERSION 3.20)
project(NICAM_DCKERNEL LANGUAGES CXX)

# include architecture settings
include(config/archi_flags.cmake)

# Set C++ standard
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Find Kokkos (assumes it was installed with CMake)
# !!!!! Dont forget Specify -DKokkos_ROOT first !!!!!!!!
find_package(Kokkos REQUIRED)

# Include header files
include_directories(include)

# Collect all source files from src/
file(GLOB_RECURSE SOURCES CONFIGURE_DEPENDS src/*.cpp)

# Create executable
add_executable(physicskernel_microphysics.exe ${SOURCES})

# Link Kokkos
target_link_libraries(physicskernel_microphysics.exe Kokkos::kokkos)

# Copy executable to ./run right after build
add_custom_command(TARGET physicskernel_microphysics.exe POST_BUILD
  COMMAND ${CMAKE_COMMAND} -E copy_if_different
          $<TARGET_FILE:physicskernel_microphysics.exe>
          ${CMAKE_SOURCE_DIR}/run/
  COMMENT "Copying physicskernel_microphysics.exe to ${CMAKE_SOURCE_DIR}/run"
)

# Optional: show compile flags
message(STATUS "Compiling with CXX Flags: ${CMAKE_CXX_FLAGS}")
