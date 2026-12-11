# ─── API documentation: the `ctr_docs` target ─────────────────────────────────
#   cmake -DCTR_BUILD_DOCS=ON ...  &&  cmake --build <dir> --target ctr_docs
# Output: <build>/docs/html/index.html. Doxygen warnings fail the build.
find_package(Doxygen 1.9 REQUIRED OPTIONAL_COMPONENTS dot)

option(CTR_DOCS_WARN_AS_ERROR "Fail the documentation build on Doxygen warnings" ON)

set(CTR_DOCS_OUTPUT_DIR ${CMAKE_CURRENT_BINARY_DIR})

if(CTR_DOCS_INTERNAL)
    # Developer documentation: also the private implementation in src/.
    set(CTR_DOCS_INTERNAL_INPUT "${PROJECT_SOURCE_DIR}/src")
    set(CTR_DOCS_INTERNAL_FLAG YES)
    set(CTR_DOCS_EXCLUDE_SYMBOLS "")
else()
    set(CTR_DOCS_INTERNAL_INPUT "")
    set(CTR_DOCS_INTERNAL_FLAG NO)
    set(CTR_DOCS_EXCLUDE_SYMBOLS "ctr::detail ctr::detail::*")
endif()

if(CTR_DOCS_WARN_AS_ERROR)
    set(CTR_DOCS_WARN_AS_ERROR FAIL_ON_WARNINGS)
else()
    set(CTR_DOCS_WARN_AS_ERROR NO)
endif()

if(TARGET Doxygen::dot)
    set(CTR_DOCS_HAVE_DOT YES)
    get_target_property(_ctr_dot Doxygen::dot IMPORTED_LOCATION)
    get_filename_component(CTR_DOCS_DOT_PATH "${_ctr_dot}" DIRECTORY)
else()
    set(CTR_DOCS_HAVE_DOT NO)
    set(CTR_DOCS_DOT_PATH "")
endif()

configure_file(Doxyfile.in ${CMAKE_CURRENT_BINARY_DIR}/Doxyfile @ONLY)

add_custom_target(ctr_docs
    COMMAND Doxygen::doxygen ${CMAKE_CURRENT_BINARY_DIR}/Doxyfile
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
    DEPENDS ${CMAKE_CURRENT_BINARY_DIR}/Doxyfile
    COMMENT "Generating API documentation with Doxygen (${CMAKE_CURRENT_BINARY_DIR}/html)"
    VERBATIM)
