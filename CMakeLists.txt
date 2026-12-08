# ---------------------------------------------------------------------------
# STEER -- top-level CMake build
#
#   git submodule update --init --recursive
#   cmake -S . -B build-rel -DCMAKE_BUILD_TYPE=Release
#   cmake --build build-rel -j 8
#   ctest --test-dir build-rel --output-on-failure
#
# AMReX comes from the submodule in external/amrex, pinned to a fixed SHA.
# To use an installed AMReX instead:
#
#   cmake -S . -B build-rel -DSTEER_USE_INTERNAL_AMREX=OFF -DAMReX_ROOT=/path
# ---------------------------------------------------------------------------
cmake_minimum_required(VERSION 3.25)   # required by the pinned AMReX

project(steer
        VERSION 1.0.0
        DESCRIPTION "Stand-alone AMReX steady RANS solver for the atmospheric boundary layer"
        LANGUAGES C CXX)

# AMReX at the pinned SHA uses C++20 in its headers.
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR})

# Which STEER_* options were given (on this command line or in the cache) before
# the defaults below are set: those win over the old names (see the aliases).
set(STEER_OPTION_SUFFIXES MPI FFT HYPRE TESTING USE_INTERNAL_AMREX ENABLE_TESTS
                          PRECISION GPU_BACKEND MPIEXEC_PREFLAGS)
foreach(opt IN LISTS STEER_OPTION_SUFFIXES)
    set(_steer_given_${opt} OFF)
    if(DEFINED CACHE{STEER_${opt}})
        set(_steer_given_${opt} ON)
    endif()
endforeach()

option(STEER_MPI                "Build with MPI"                                   ON)
option(STEER_FFT                "Build AMReX FFT (required by the Poisson layer)"   ON)
option(STEER_HYPRE              "Build AMReX with hypre (optional preconditioner)" OFF)
option(STEER_TESTING            "AMReX_TESTING + assertions (SNaN fills, as GPU CI)" OFF)
option(STEER_USE_INTERNAL_AMREX "Use the AMReX git submodule"                      ON)
option(STEER_ENABLE_TESTS       "Build the unit tests and register all tests"      ON)

# STEER runs flat MPI (and GPUs), never OpenMP threads: its own loops have no
# OpenMP regions. STEER_OMP was removed; it set AMReX_OMP, which
# threaded only AMReX's internal loops. An OFF left in an existing build
# directory's cache is dropped; ON stops, after dropping it from the cache so
# the next configure without it goes through.
# The same for its old names GUST_OMP and ABLSTEADY_OMP (see the aliases below).
if(STEER_OMP OR GUST_OMP OR ABLSTEADY_OMP)
    unset(STEER_OMP CACHE)
    unset(GUST_OMP CACHE)
    unset(ABLSTEADY_OMP CACHE)
    message(FATAL_ERROR "STEER_OMP was removed: STEER runs MPI (and GPUs), not OpenMP. "
                        "It is now dropped from this build directory; configure again without it.")
endif()
unset(STEER_OMP CACHE)
unset(GUST_OMP CACHE)
unset(ABLSTEADY_OMP CACHE)

set(STEER_PRECISION DOUBLE CACHE STRING "Floating-point precision: DOUBLE or SINGLE")
set_property(CACHE STEER_PRECISION PROPERTY STRINGS DOUBLE SINGLE)

# GPU backend, passed to AMReX. Kestrel's GPU nodes are H100 (CUDA arch 9.0).
# HIP (AMD) and SYCL (Intel) need the vendor compiler as CMAKE_CXX_COMPILER
# (ROCm clang++, icpx) and, for HIP, AMReX_AMD_ARCH. The FFT library follows
# the backend (AMReX FFT): FFTW on the CPU, cuFFT, rocFFT or oneMKL.
set(STEER_GPU_BACKEND NONE CACHE STRING "GPU backend: NONE, CUDA, HIP or SYCL")
set_property(CACHE STEER_GPU_BACKEND PROPERTY STRINGS NONE CUDA HIP SYCL)

# Extra flags for mpiexec in the tests (CI passes --oversubscribe to Open MPI
# so 4-rank tests run on 2-core runners).
set(STEER_MPIEXEC_PREFLAGS "" CACHE STRING "Extra mpiexec flags for the tests")

# The solver was called ablsteady until October 2026 and GUST until December
# 2026. The old cache options (-DGUST_MPI=OFF, -DABLSTEADY_MPI=OFF and so on)
# still work: each sets its STEER_* option, with a warning, and is then removed
# from the cache. A STEER_* option that was given wins over the old names; else,
# if both old names are given, ABLSTEADY_* (the older) is used. A build
# directory configured under GUST holds every GUST_* option in its cache, so
# its first configure as STEER carries those values over, with one warning
# each. (message(DEPRECATION) would be silent on a second configure: AMReX sets
# CMAKE_WARN_DEPRECATED=OFF in the cache.)
foreach(opt IN LISTS STEER_OPTION_SUFFIXES)
    foreach(old GUST ABLSTEADY)
        if(DEFINED ${old}_${opt})
            if(_steer_given_${opt})
                message(WARNING "${old}_${opt} is deprecated and ignored: STEER_${opt} is given")
            else()
                message(WARNING "${old}_${opt} is deprecated; use STEER_${opt}")
                set_property(CACHE STEER_${opt} PROPERTY VALUE "${${old}_${opt}}")
            endif()
            unset(${old}_${opt} CACHE)
        endif()
    endforeach()
endforeach()

# The Poisson layer uses AMReX's FFT module for its
# preconditioner; stop before AMReX is configured without it.
if(NOT STEER_FFT)
    message(FATAL_ERROR "STEER needs STEER_FFT=ON: the Poisson layer uses AMReX's FFT module")
endif()

foreach(opt PRECISION GPU_BACKEND)
    get_property(allowed CACHE STEER_${opt} PROPERTY STRINGS)
    if(NOT STEER_${opt} IN_LIST allowed)
        message(FATAL_ERROR "STEER_${opt}=${STEER_${opt}} is not one of: ${allowed}")
    endif()
endforeach()

if(STEER_GPU_BACKEND STREQUAL "CUDA")
    enable_language(CUDA)
endif()

# --- AMReX ----------------------------------------------------------------
if(STEER_USE_INTERNAL_AMREX)
    if(NOT EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/external/amrex/CMakeLists.txt)
        message(FATAL_ERROR
            "The AMReX submodule is empty. Run:\n"
            "  git submodule update --init --recursive")
    endif()

    set(AMReX_SPACEDIM       3)
    set(AMReX_PRECISION      ${STEER_PRECISION})
    set(AMReX_MPI            ${STEER_MPI})
    set(AMReX_OMP            OFF)
    set(AMReX_FFT            ${STEER_FFT})
    set(AMReX_HYPRE          ${STEER_HYPRE})
    set(AMReX_GPU_BACKEND    ${STEER_GPU_BACKEND})
    set(AMReX_FORTRAN        OFF)
    set(AMReX_INSTALL        OFF)
    set(AMReX_LINEAR_SOLVERS ON)
    set(AMReX_PARTICLES      OFF)
    set(AMReX_AMRLEVEL       OFF)
    set(AMReX_EB             OFF)
    # fcompare is the comparison tool for the regression tests.
    set(AMReX_PLOTFILE_TOOLS ON)
    if(STEER_TESTING)
        set(AMReX_TESTING    ON)
        set(AMReX_ASSERTIONS ON)
    endif()

    add_subdirectory(external/amrex)
    # For AMReXTargetHelpers (setup_target_for_cuda_compilation).
    list(APPEND CMAKE_MODULE_PATH ${CMAKE_CURRENT_SOURCE_DIR}/external/amrex/Tools/CMake)
else()
    find_package(AMReX REQUIRED 3D ${STEER_PRECISION} FFT)
    if(AMReX_OMP_FOUND)
        message(FATAL_ERROR "The AMReX found in ${AMReX_DIR} was built with OpenMP (AMReX_OMP=ON). "
                            "STEER runs MPI (and GPUs), not OpenMP: use an AMReX built with AMReX_OMP=OFF, "
                            "or the submodule (STEER_USE_INTERNAL_AMREX=ON).")
    endif()
endif()

# MSVC: M_PI and friends need _USE_MATH_DEFINES; NOMINMAX keeps <windows.h>
# (pulled in by MS-MPI and the CUDA runtime) from defining min and max macros.
if(WIN32)
    add_compile_definitions(_USE_MATH_DEFINES NOMINMAX)
endif()

add_subdirectory(Source)

# --- Tests ----------------------------------------------------------------
if(STEER_ENABLE_TESTS)
    enable_testing()
    find_package(Python3 COMPONENTS Interpreter REQUIRED)
    add_subdirectory(Tests)
endif()
