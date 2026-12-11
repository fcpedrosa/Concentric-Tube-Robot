include(FetchContent)

# Catch2 v3: prefer a system installation, fall back to FetchContent.
FetchContent_Declare(Catch2
    GIT_REPOSITORY https://github.com/catchorg/Catch2.git
    GIT_TAG v3.16.0
    SYSTEM # treat Catch2 headers as system headers under -Werror
    FIND_PACKAGE_ARGS 3)
FetchContent_MakeAvailable(Catch2)

# catch_discover_tests lives in Catch.cmake (shipped in extras/ of the source
# tree; on the install side it sits next to the package config, which Catch2's
# config script adds to CMAKE_MODULE_PATH).
if(catch2_SOURCE_DIR)
    list(APPEND CMAKE_MODULE_PATH ${catch2_SOURCE_DIR}/extras)
endif()
include(Catch)

# ── Unit tests: fast, no ODE integration beyond single FK solves ─────────────
add_executable(ctr_unit_tests
    unit/test_backbone_ode.cpp
    unit/test_ctr_api.cpp
    unit/test_linear_algebra.cpp
    unit/test_math.cpp
    unit/test_root_finders.cpp
    unit/test_segmentation.cpp
    unit/test_telescopic_limits.cpp
    unit/test_tube.cpp
)
target_link_libraries(ctr_unit_tests PRIVATE ctr::kinematics Catch2::Catch2WithMain)
ctr_apply_project_settings(ctr_unit_tests)
# Tests may include private headers (src/detail) to exercise internals.
target_include_directories(ctr_unit_tests PRIVATE support ${PROJECT_SOURCE_DIR}/src)
catch_discover_tests(ctr_unit_tests PROPERTIES LABELS "unit")

# ── Regression tests: analytic anchors, golden values, IK, solvers ───────────
add_executable(ctr_regression_tests
    regression/test_fk_anchors.cpp
    regression/test_fk_golden.cpp
    regression/test_ik.cpp
    regression/test_solvers.cpp
)
target_link_libraries(ctr_regression_tests PRIVATE ctr::kinematics Catch2::Catch2WithMain)
ctr_apply_project_settings(ctr_regression_tests)
# Tests may include private headers (src/detail) to exercise internals.
target_include_directories(ctr_regression_tests PRIVATE support ${PROJECT_SOURCE_DIR}/src)
catch_discover_tests(ctr_regression_tests PROPERTIES LABELS "regression" TIMEOUT 300)

# ── Slow tests: convergence studies etc. (excluded from quick runs via -LE slow)
add_executable(ctr_slow_tests
    slow/test_convergence.cpp
)
target_link_libraries(ctr_slow_tests PRIVATE ctr::kinematics Catch2::Catch2WithMain)
ctr_apply_project_settings(ctr_slow_tests)
# Tests may include private headers (src/detail) to exercise internals.
target_include_directories(ctr_slow_tests PRIVATE support ${PROJECT_SOURCE_DIR}/src)
catch_discover_tests(ctr_slow_tests PROPERTIES LABELS "slow" TIMEOUT 900)

# ── Package tests: install to a scratch prefix, then build and run a consumer
#    project against it with find_package(). Skipped under sanitizers (the
#    consumer would need the same instrumentation).
if(CTR_INSTALL AND NOT CTR_ENABLE_SANITIZERS)
    set(_ctr_prefix ${CMAKE_CURRENT_BINARY_DIR}/package-prefix)
    add_test(NAME ctr_package_install
        COMMAND ${CMAKE_COMMAND} --install ${PROJECT_BINARY_DIR} --prefix ${_ctr_prefix} --config $<CONFIG>)
    set_tests_properties(ctr_package_install PROPERTIES FIXTURES_SETUP ctr_package LABELS "package")

    add_test(NAME ctr_package_consumer
        COMMAND ${CMAKE_CTEST_COMMAND}
            --build-and-test ${CMAKE_CURRENT_SOURCE_DIR}/package ${CMAKE_CURRENT_BINARY_DIR}/package-consumer
            --build-generator ${CMAKE_GENERATOR}
            --build-config $<CONFIG>
            --build-options
                -DCMAKE_PREFIX_PATH=${_ctr_prefix}
                -DCMAKE_CXX_COMPILER=${CMAKE_CXX_COMPILER}
                -DCMAKE_BUILD_TYPE=$<CONFIG>
            --test-command consumer)
    set_tests_properties(ctr_package_consumer PROPERTIES FIXTURES_REQUIRED ctr_package LABELS "package")
endif()
