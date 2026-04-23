cmake_minimum_required(VERSION 3.9.2)

# Set compilers BEFORE project() command
set(CMAKE_C_COMPILER gcc)
set(CMAKE_CXX_COMPILER g++)

project(gRMAT LANGUAGES CXX)

# Set C++ standard
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# Set build type to Release BEFORE adding subdirectories
if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

# Find MPI
find_package(MPI REQUIRED)

# Disable interprocedural optimization for compatibility
# This is necessary for some systems where IPO can cause issues with MPI
set(CMAKE_INTERPROCEDURAL_OPTIMIZATION OFF)
set(CMAKE_INTERPROCEDURAL_OPTIMIZATION_CXX OFF)
set(CMAKE_INTERPROCEDURAL_OPTIMIZATION_C OFF)

# Disable LTO in rmat library to prevent IPO checks
set(RMAT_USE_LTO OFF CACHE BOOL "Disable LTO for rmat library" FORCE)

# Disable MKL usage in rmat library (optional optimization)
set(RMAT_USE_MKL OFF CACHE BOOL "Disable MKL for rmat library" FORCE)

# Disable clip and flip in rmat library (optional feature)
set(RMAT_CLIPFLIP OFF CACHE BOOL "Disable clip and flip for rmat library" FORCE)

# Prevent IPO checks in subdirectories
set(CMAKE_POLICY_DEFAULT_CMP0069 NEW)

# Override the check_ipo_supported function to prevent IPO checks
function(check_ipo_supported)
    # Do nothing - IPO is disabled globally
    set(${ARGV0} FALSE PARENT_SCOPE)
endfunction()


# Configure MXX to only build the header-only library
set(MXX_BUILD_TESTS OFF CACHE BOOL "Don't build MXX tests" FORCE)
set(MXX_BUILD_UTILS OFF CACHE BOOL "Don't build MXX utilities" FORCE)
set(MXX_ENABLE_COVERAGE OFF CACHE BOOL "Don't enable MXX coverage" FORCE)
set(MXX_TRAVIS OFF CACHE BOOL "Don't use MXX travis settings" FORCE)

# Force-include <cstdint> for tlx/rmat (needed on GCC 13+ where uint32_t/uint64_t
# are no longer transitively included). Applied globally so it reaches the tlx
# subdirectory sources without modifying the submodule.
add_compile_options(-include cstdint)

# Add subdirectories for the libraries
# Add mxx library (header-only MPI utilities)
add_subdirectory(${CMAKE_CURRENT_SOURCE_DIR}/../../lib/mxx mxx)

# Add rmat library (R-MAT graph generator)
add_subdirectory(${CMAKE_CURRENT_SOURCE_DIR}/../../lib/rmat rmat)

# Create the main executable
add_executable(grmat1 src/grmat.cpp)

# Link libraries to the executable
target_link_libraries(grmat1
    mxx           # MPI utilities
    rmat          # R-MAT graph generator
    ${MPI_CXX_LIBRARIES}
)

# Set include directories
target_include_directories(grmat1 PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/src
    ${MPI_CXX_INCLUDE_PATH}
)

# Set compile features
target_compile_features(grmat1 PRIVATE cxx_std_17)

# Add MPI compile flags if needed
if(MPI_CXX_COMPILE_FLAGS)
    set_target_properties(grmat1 PROPERTIES
        COMPILE_FLAGS "${MPI_CXX_COMPILE_FLAGS}")
endif()

# Add MPI link flags if needed
if(MPI_CXX_LINK_FLAGS)
    set_target_properties(grmat1 PROPERTIES
        LINK_FLAGS "${MPI_CXX_LINK_FLAGS}")
endif()

# Enable threading support
find_package(Threads REQUIRED)
target_link_libraries(grmat1 Threads::Threads)

# Compiler-specific flags
if(NOT MSVC)
    # Enable pthread
    target_compile_options(grmat1 PRIVATE -pthread)

    # Enable warnings
    target_compile_options(grmat1 PRIVATE -Wall -Wextra -Wpedantic)

    # Enable native optimizations
    include(CheckCXXCompilerFlag)
    check_cxx_compiler_flag("-march=native" HAS_MARCH_NATIVE)
    if(HAS_MARCH_NATIVE)
        target_compile_options(grmat1 PRIVATE -march=native)
    endif()

    # Enable debug info
    target_compile_options(grmat1 PRIVATE -g)
endif()

# Optional: Set build type if not specified
if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

# Print configuration info
message(STATUS "Build type: ${CMAKE_BUILD_TYPE}")
message(STATUS "C++ standard: ${CMAKE_CXX_STANDARD}")
message(STATUS "C++ compiler: ${CMAKE_CXX_COMPILER}")
message(STATUS "C compiler: ${CMAKE_C_COMPILER}")
message(STATUS "MPI found: ${MPI_FOUND}")
if(MPI_FOUND)
    message(STATUS "MPI include paths: ${MPI_CXX_INCLUDE_PATH}")
    message(STATUS "MPI libraries: ${MPI_CXX_LIBRARIES}")
endif()

# Add custom target to recompile only grmat.cpp (fast compilation)
add_custom_target(fast
    COMMAND ${CMAKE_COMMAND} --build ${CMAKE_BINARY_DIR} --target grmat1 --parallel
    DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/src/grmat.cpp
    COMMENT "Fast recompilation of grmat.cpp only..."
    VERBATIM
)

# Add custom target to run with default parameters
add_custom_target(run-default
    COMMAND mpirun -np ${NP} ${CMAKE_BINARY_DIR}/grmat1 20 4 16 0.57 0.19 0.19 3636192443 9 65536 s20cc4.mtx 1
    COMMENT "Run grmat1 with default R-MAT parameters (use -DNP=<number> to set processor count, default=24)"
    VERBATIM
)

# Set default processor count if not specified
if(NOT DEFINED NP)
    set(NP 24)
endif()