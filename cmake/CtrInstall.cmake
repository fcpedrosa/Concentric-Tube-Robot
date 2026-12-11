# Installation and CMake package export of ctr::kinematics.
#
# Installs the library, its public and generated headers (FILE_SET HEADERS),
# and a relocatable ctr_kinematics package consumable with
#   find_package(ctr_kinematics 4 CONFIG REQUIRED)
#   target_link_libraries(app PRIVATE ctr::kinematics)
include_guard(GLOBAL)

include(CMakePackageConfigHelpers)

set(CTR_INSTALL_CMAKEDIR "${CMAKE_INSTALL_LIBDIR}/cmake/ctr_kinematics"
    CACHE STRING "Install directory of the ctr_kinematics CMake package files")
mark_as_advanced(CTR_INSTALL_CMAKEDIR)

install(TARGETS ctr_kinematics
    EXPORT ctr_kinematics-targets
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR} COMPONENT ctr_runtime
    LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR} COMPONENT ctr_runtime NAMELINK_COMPONENT ctr_development
    ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR} COMPONENT ctr_development
    FILE_SET HEADERS DESTINATION ${CMAKE_INSTALL_INCLUDEDIR} COMPONENT ctr_development)

install(EXPORT ctr_kinematics-targets
    NAMESPACE ctr::
    DESTINATION ${CTR_INSTALL_CMAKEDIR}
    COMPONENT ctr_development)

configure_package_config_file(
    ${PROJECT_SOURCE_DIR}/cmake/ctr_kinematics-config.cmake.in
    ${PROJECT_BINARY_DIR}/ctr_kinematics-config.cmake
    INSTALL_DESTINATION ${CTR_INSTALL_CMAKEDIR})

write_basic_package_version_file(
    ${PROJECT_BINARY_DIR}/ctr_kinematics-config-version.cmake
    COMPATIBILITY SameMajorVersion)

install(FILES
    ${PROJECT_BINARY_DIR}/ctr_kinematics-config.cmake
    ${PROJECT_BINARY_DIR}/ctr_kinematics-config-version.cmake
    DESTINATION ${CTR_INSTALL_CMAKEDIR}
    COMPONENT ctr_development)
