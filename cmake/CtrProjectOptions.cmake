# Build-tree-only settings shared by every target of this project: warnings,
# sanitizers, -march=native, LTO and clang-tidy. Nothing here is exported or
# imposed on consumers of the installed package.
include_guard(GLOBAL)

add_library(ctr_project_options INTERFACE)

# ─── Warnings ─────────────────────────────────────────────────────────────────
if(CTR_ENABLE_WARNINGS)
    if(MSVC)
        target_compile_options(ctr_project_options INTERFACE
            /W4 /permissive- $<$<BOOL:${CTR_WARNINGS_AS_ERRORS}>:/WX>)
    else()
        target_compile_options(ctr_project_options INTERFACE
            -Wall
            -Wextra
            -Wpedantic
            -Wshadow
            -Wconversion
            -Wsign-conversion
            -Wold-style-cast
            -Wcast-align
            -Wnon-virtual-dtor
            -Woverloaded-virtual
            -Wnull-dereference
            -Wdouble-promotion
            -Wimplicit-fallthrough
            -Wformat=2
            $<$<BOOL:${CTR_WARNINGS_AS_ERRORS}>:-Werror>)
    endif()
endif()

# ─── Machine-specific code generation ─────────────────────────────────────────
if(CTR_ENABLE_NATIVE AND NOT MSVC)
    target_compile_options(ctr_project_options INTERFACE -march=native)
endif()

# ─── Sanitizers ───────────────────────────────────────────────────────────────
if(CTR_ENABLE_SANITIZERS)
    if(CMAKE_CXX_COMPILER_ID MATCHES "Clang|GNU")
        list(JOIN CTR_SANITIZERS "," _ctr_sanitizer_list)
        target_compile_options(ctr_project_options INTERFACE
            -fsanitize=${_ctr_sanitizer_list} -fno-omit-frame-pointer -fno-sanitize-recover=all)
        target_link_options(ctr_project_options INTERFACE -fsanitize=${_ctr_sanitizer_list})
    else()
        message(WARNING "CTR_ENABLE_SANITIZERS is only supported for GCC and Clang; ignoring.")
    endif()
endif()

# ─── LTO ──────────────────────────────────────────────────────────────────────
set(CTR_IPO_ENABLED OFF)
if(CTR_ENABLE_LTO)
    include(CheckIPOSupported)
    check_ipo_supported(RESULT _ctr_ipo_ok OUTPUT _ctr_ipo_msg LANGUAGES CXX)
    if(_ctr_ipo_ok)
        set(CTR_IPO_ENABLED ON)
    else()
        message(WARNING "IPO/LTO not supported: ${_ctr_ipo_msg}")
    endif()
endif()

# ─── clang-tidy ───────────────────────────────────────────────────────────────
if(CTR_ENABLE_CLANG_TIDY)
    find_program(CTR_CLANG_TIDY_EXE NAMES clang-tidy REQUIRED)
endif()

#[=======================================================================[.rst:
ctr_apply_project_settings(<target> [TIDY])

Links <target> privately against ctr_project_options and enables LTO when
requested. With TIDY, also runs clang-tidy on the target's sources when
CTR_ENABLE_CLANG_TIDY is ON.
#]=======================================================================]
function(ctr_apply_project_settings target)
    cmake_parse_arguments(PARSE_ARGV 1 arg "TIDY" "" "")
    target_link_libraries(${target} PRIVATE "$<BUILD_LOCAL_INTERFACE:ctr_project_options>")
    set_target_properties(${target} PROPERTIES CXX_EXTENSIONS OFF)
    if(CTR_IPO_ENABLED)
        set_target_properties(${target} PROPERTIES INTERPROCEDURAL_OPTIMIZATION ON)
    endif()
    if(arg_TIDY AND CTR_ENABLE_CLANG_TIDY)
        set_target_properties(${target} PROPERTIES CXX_CLANG_TIDY "${CTR_CLANG_TIDY_EXE}")
    endif()
endfunction()
