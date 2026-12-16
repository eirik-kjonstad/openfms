cmake_minimum_required(VERSION 3.18)

project(OpenFMS LANGUAGES Fortran)
set(CMAKE_Fortran_PREPROCESS ON)

# The version is defined in a single place, the VERSION file, shared with the Makefile build
file(STRINGS "${CMAKE_CURRENT_SOURCE_DIR}/VERSION" _openfms_version LIMIT_COUNT 1)
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/VERSION")
set(OPENFMS_VERSION "v${_openfms_version}")

option(OPENFMS_ENABLE_NATIVE_OPTIMIZATION "Optimize release builds for the current CPU" OFF)

# Set standard build type to debug if not specified
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Debug CACHE STRING "Build type" FORCE)
endif()

set(OPENFMS_BACKEND "toy" CACHE STRING "OpenFMS backend")
set_property(CACHE OPENFMS_BACKEND PROPERTY STRINGS toy libndi)

if(OPENFMS_BACKEND STREQUAL "zero")
  message(DEPRECATION "OPENFMS_BACKEND=zero is deprecated, use OPENFMS_BACKEND=toy instead.")
  set(OPENFMS_BACKEND "toy" CACHE STRING "OpenFMS backend" FORCE)
elseif(OPENFMS_BACKEND STREQUAL "et")
  message(WARNING "OPENFMS_BACKEND=et is deprecated; use OPENFMS_BACKEND=libndi.")
  set(OPENFMS_BACKEND "libndi" CACHE STRING "OpenFMS backend" FORCE)
endif()

if(NOT OPENFMS_BACKEND STREQUAL "toy" AND NOT OPENFMS_BACKEND STREQUAL "libndi")
  message(FATAL_ERROR
    "Unsupported OPENFMS_BACKEND=${OPENFMS_BACKEND}. "
    "Supported CMake backends are toy and libndi. "
    "Use the Makefile build for TeraChem or Quantics."
  )
endif()

if(OPENFMS_BACKEND STREQUAL "libndi")
  find_package(libndi QUIET)
  if(NOT libndi_FOUND)
    message(FATAL_ERROR
      "OPENFMS_BACKEND=libndi requires the libndi CMake package, but CMake "
      "could not find it.\n"
      "Install libndi first, then configure OpenFMS with one of:\n"
      "  cmake -S . -B build -DOPENFMS_BACKEND=libndi "
      "-DCMAKE_PREFIX_PATH=/path/to/libndi/install\n"
      "  cmake -S . -B build -DOPENFMS_BACKEND=libndi "
      "-Dlibndi_DIR=/path/to/libndiConfig.cmake\n"
      "Make sure OpenFMS and libndi are built with compatible Fortran "
      "compilers and runtime libraries."
    )
  endif()
  if(NOT TARGET libndi::libndi)
    message(FATAL_ERROR
      "CMake found libndi, but the package does not provide the expected "
      "imported target libndi::libndi. Please use a libndi installation that "
      "exports a CMake package compatible with OpenFMS."
    )
  endif()
endif()

# Source and compiler configuration
include(cmake/OpenFMSSources.cmake)
include(cmake/OpenFMSCompilerOptions.cmake)
include(cmake/OpenFMSBuildInfo.cmake)
include(cmake/OpenFMSTargets.cmake)

# Add targets
openfms_add_build_info(OPENFMS_BUILD_INFO_SOURCE)
openfms_add_core_library(openfms_core)
if(OPENFMS_BACKEND STREQUAL "libndi")
  target_link_libraries(openfms_core PUBLIC libndi::libndi)
  target_compile_definitions(openfms_core PUBLIC OPENFMS_ENABLE_LIBNDI)

  # Older LibNDI releases report rejection without a diagnostic string.
  include(CheckFortranSourceCompiles)
  include(CMakePushCheckState)
  cmake_push_check_state(RESET)
  set(CMAKE_REQUIRED_LIBRARIES libndi::libndi)
  unset(OPENFMS_LIBNDI_HAS_REJECTION_REASON CACHE)
  check_fortran_source_compiles([=[
    program check_reason
      use ndi_fortran_api, only: ndi_session
      implicit none
      type(ndi_session) :: session
      print *, session%rejection_reason()
    end program
  ]=] OPENFMS_LIBNDI_HAS_REJECTION_REASON SRC_EXT F90)
  cmake_pop_check_state()
  if(OPENFMS_LIBNDI_HAS_REJECTION_REASON)
    target_compile_definitions(openfms_core PRIVATE OPENFMS_LIBNDI_HAS_REJECTION_REASON)
  endif()
endif()
openfms_add_executable(openfms openfms_core "${OPENFMS_BUILD_INFO_SOURCE}")

# Compiler flag exception: EISPACK is old fixed-form Fortran
if(CMAKE_Fortran_COMPILER_ID MATCHES "GNU")
  set_source_files_properties(
    src/modules/EispackModule.f PROPERTIES COMPILE_OPTIONS "-std=legacy"
  )
endif()

# Add test suite
include(CTest)

include(cmake/OpenFMSUnitTests.cmake)
openfms_add_unit_tests(openfms_core)

include(cmake/OpenFMSIntegrationTests.cmake)
openfms_add_integration_tests(openfms)
