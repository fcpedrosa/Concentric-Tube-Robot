# ─── ctr::kinematics ──────────────────────────────────────────────────────────
add_library(ctr_kinematics)
add_library(ctr::kinematics ALIAS ctr_kinematics)

# Generated public headers: symbol-export macros and the version constants.
include(GenerateExportHeader)
generate_export_header(ctr_kinematics
    BASE_NAME CTR
    EXPORT_FILE_NAME ${PROJECT_BINARY_DIR}/include/ctr/export.hpp)
configure_file(${PROJECT_SOURCE_DIR}/cmake/version.hpp.in ${PROJECT_BINARY_DIR}/include/ctr/version.hpp @ONLY)

target_sources(ctr_kinematics
    PRIVATE
        Backbone.cpp
        CTR.cpp
        Tube.cpp
        detail/BackboneOde.cpp
        detail/InverseKinematics.cpp
        detail/Kinematics.cpp
        detail/Segmentation.cpp
        detail/ShootingModel.cpp
        detail/TelescopicLimits.cpp
    PUBLIC
        FILE_SET HEADERS
        BASE_DIRS
            ${PROJECT_SOURCE_DIR}/include
            ${PROJECT_BINARY_DIR}/include
        FILES
            ${PROJECT_SOURCE_DIR}/include/ctr/Angles.hpp
            ${PROJECT_SOURCE_DIR}/include/ctr/Backbone.hpp
            ${PROJECT_SOURCE_DIR}/include/ctr/CTR.hpp
            ${PROJECT_SOURCE_DIR}/include/ctr/Tube.hpp
            ${PROJECT_SOURCE_DIR}/include/ctr/Types.hpp
            ${PROJECT_BINARY_DIR}/include/ctr/export.hpp
            ${PROJECT_BINARY_DIR}/include/ctr/version.hpp)

# Private headers (detail/*.hpp) are included relative to this directory.
target_include_directories(ctr_kinematics PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})

target_compile_features(ctr_kinematics PUBLIC cxx_std_23)

set_target_properties(ctr_kinematics PROPERTIES
    EXPORT_NAME kinematics
    VERSION ${PROJECT_VERSION}
    SOVERSION ${PROJECT_VERSION_MAJOR}
    CXX_VISIBILITY_PRESET hidden
    VISIBILITY_INLINES_HIDDEN ON)

# A static library exports nothing: tell the export header (in this build and
# in consumers of the installed package) that the macros must expand to nothing.
get_target_property(_ctr_type ctr_kinematics TYPE)
if(_ctr_type STREQUAL "STATIC_LIBRARY")
    target_compile_definitions(ctr_kinematics PUBLIC CTR_STATIC_DEFINE)
endif()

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
