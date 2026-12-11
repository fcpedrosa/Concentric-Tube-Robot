# ─── ctr::kinematics ──────────────────────────────────────────────────────────
add_library(ctr_kinematics)
add_library(ctr::kinematics ALIAS ctr_kinematics)

target_sources(ctr_kinematics
    PRIVATE
        BVPSolver.cpp
        CTR.cpp
        ODESystem.cpp
        Segment.cpp
        Tube.cpp
    PUBLIC
        FILE_SET HEADERS
        BASE_DIRS ${PROJECT_SOURCE_DIR}/include
        FILES
            ${PROJECT_SOURCE_DIR}/include/ctr/CTR.hpp
            ${PROJECT_SOURCE_DIR}/include/ctr/ODESystem.hpp
            ${PROJECT_SOURCE_DIR}/include/ctr/Segment.hpp
            ${PROJECT_SOURCE_DIR}/include/ctr/Tube.hpp
            ${PROJECT_SOURCE_DIR}/include/ctr/Types.hpp
            ${PROJECT_SOURCE_DIR}/include/ctr/detail/mathOperations.hpp)

# Private headers of the implementation live next to the sources.
target_include_directories(ctr_kinematics PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})

target_compile_features(ctr_kinematics PUBLIC cxx_std_23)

set_target_properties(ctr_kinematics PROPERTIES
    EXPORT_NAME kinematics
    VERSION ${PROJECT_VERSION}
    SOVERSION ${PROJECT_VERSION_MAJOR})

# Blaze is header-only, so its configuration must be PUBLIC: consumers have to
# compile against the same settings. Shared-memory parallelization only adds
# dispatch overhead (and an OpenMP dependency) for this library's small
# fixed-size kernels, and the BLAS mode is never used (distro builds of Blaze
# often enable it, which would otherwise require cblas.h).
target_compile_definitions(ctr_kinematics PUBLIC
    BLAZE_USE_SHARED_MEMORY_PARALLELIZATION=0
    BLAZE_BLAS_MODE=0)

target_link_libraries(ctr_kinematics
    PUBLIC
        blaze::blaze
    PRIVATE
        # Header-only and used only in .cpp files: a build-time dependency that
        # never reaches the exported link interface.
        "$<BUILD_INTERFACE:Boost::headers>")

ctr_apply_project_settings(ctr_kinematics TIDY)
