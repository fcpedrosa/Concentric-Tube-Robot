cmake_minimum_required(VERSION 3.26)

project(ctr_kinematics
    VERSION 3.0.0
    DESCRIPTION "Cosserat-rod kinematics for three-tube concentric tube robots"
    HOMEPAGE_URL "https://github.com/fcpedrosa/Concentric-Tube-Robot"
    LANGUAGES CXX)

list(APPEND CMAKE_MODULE_PATH "${PROJECT_SOURCE_DIR}/cmake")

# ─── Options ──────────────────────────────────────────────────────────────────
# Everything that only matters when developing this project defaults to ON when
# it is the top-level project and OFF when it is vendored via add_subdirectory()
# or FetchContent.
include(CMakeDependentOption)

option(BUILD_SHARED_LIBS "Build ctr_kinematics as a shared library" OFF)
option(CTR_INSTALL "Generate install and package-export rules" ${PROJECT_IS_TOP_LEVEL})
option(CTR_BUILD_EXAMPLES "Build the example executables" ${PROJECT_IS_TOP_LEVEL})
option(CTR_BUILD_BENCHMARKS "Build the benchmark executable" OFF)
option(CTR_BUILD_DOCS "Add the Doxygen documentation target 'ctr_docs'" OFF)
option(CTR_DOCS_INTERNAL "Also document the private implementation (src/)" OFF)

option(CTR_ENABLE_WARNINGS "Enable the project's warning set" ${PROJECT_IS_TOP_LEVEL})
option(CTR_WARNINGS_AS_ERRORS "Treat compiler warnings as errors" OFF)
option(CTR_ENABLE_SANITIZERS "Instrument all project targets with sanitizers (GCC/Clang)" OFF)
set(CTR_SANITIZERS "address;undefined" CACHE STRING "Sanitizers used when CTR_ENABLE_SANITIZERS is ON")
option(CTR_ENABLE_NATIVE "Compile with -march=native (non-portable binaries)" OFF)
option(CTR_ENABLE_LTO "Enable interprocedural optimization (LTO) when supported" OFF)
option(CTR_ENABLE_CLANG_TIDY "Run clang-tidy on the library sources while compiling" OFF)

if(PROJECT_IS_TOP_LEVEL)
    include(CTest) # provides BUILD_TESTING (default ON)
endif()
cmake_dependent_option(CTR_BUILD_TESTS "Build the test suite" ON "PROJECT_IS_TOP_LEVEL;BUILD_TESTING" OFF)

# Build type and output directories are the parent project's business when
# this project is vendored.
if(PROJECT_IS_TOP_LEVEL)
    if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
        message(STATUS "Setting build type to 'Release' as none was specified.")
        set(CMAKE_BUILD_TYPE "Release" CACHE STRING "Build type" FORCE)
        set_property(CACHE CMAKE_BUILD_TYPE PROPERTY STRINGS "Debug" "Release" "RelWithDebInfo" "MinSizeRel")
    endif()

    set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${PROJECT_BINARY_DIR}/bin)
    set(CMAKE_LIBRARY_OUTPUT_DIRECTORY ${PROJECT_BINARY_DIR}/lib)
    set(CMAKE_ARCHIVE_OUTPUT_DIRECTORY ${PROJECT_BINARY_DIR}/lib)
endif()

# Must precede add_subdirectory(src): FILE_SET install destinations use it.
include(GNUInstallDirs)

include(CtrDependencies)
include(CtrProjectOptions)

# ─── Project tree ─────────────────────────────────────────────────────────────
add_subdirectory(src)

if(CTR_INSTALL)
    include(CtrInstall)
endif()

if(CTR_BUILD_EXAMPLES)
    add_subdirectory(examples)
endif()

if(CTR_BUILD_TESTS)
    add_subdirectory(tests)
endif()

if(CTR_BUILD_BENCHMARKS)
    add_subdirectory(benchmarks)
endif()

if(CTR_BUILD_DOCS)
    add_subdirectory(docs)
endif()
