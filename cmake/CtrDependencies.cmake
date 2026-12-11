# Third-party dependencies of ctr_kinematics.
#
#   Blaze  (PUBLIC)  — linear algebra; its types appear in the public API.
#   Boost  (PRIVATE, build-only) — the header-only Boost.Odeint RK4 stepper,
#                      used only inside src/. Consumers of an installed
#                      ctr_kinematics package do not need Boost.
include_guard(GLOBAL)

find_package(Boost 1.74 REQUIRED CONFIG)

# Blaze: prefer an installed package; otherwise fetch the 3.8.2 release (many
# distributions, e.g. Debian/Ubuntu, do not package Blaze). A fetched Blaze is
# installed alongside this library so the exported package stays consumable.
include(FetchContent)
FetchContent_Declare(blaze
    URL https://bitbucket.org/blaze-lib/blaze/downloads/blaze-3.8.2.tar.gz
    URL_HASH SHA256=4c4e1915971efbedab95790e4c5cf017d8448057fa8f8c62c46e1643bf72cbb1
    SYSTEM
    FIND_PACKAGE_ARGS 3.8 CONFIG)
# Only consulted if Blaze is fetched. Blaze's cmake_minimum_required predates
# CMP0077, so its options must be pre-seeded as cache entries: no LAPACK and
# no OpenMP (this library needs neither).
set(USE_LAPACK OFF CACHE BOOL "Blaze: require LAPACK")
set(BLAZE_SHARED_MEMORY_PARALLELIZATION OFF CACHE BOOL "Blaze: shared-memory parallelization")
set(CMAKE_EXPORT_NO_PACKAGE_REGISTRY ON) # Blaze calls export(PACKAGE)
FetchContent_MakeAvailable(blaze)
if(NOT TARGET blaze::blaze)
    add_library(blaze::blaze ALIAS blaze) # Blaze's own CMake defines no alias
endif()
