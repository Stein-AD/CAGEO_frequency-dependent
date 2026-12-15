add_library(eikonal
dirty_nasty_fmm_2d_fd.cpp
dirty_nasty_fmm_3d_fd.cpp
dirty_nasty_fmm_3d_cd2.cpp
dirty_nasty_fmm.cpp
dirty_nasty_fmm_2d_cd2.cpp
fmm_solver.cpp
strict_fmm.cpp
source_initialization.cpp
)
# Compile delayed queue specializations separately to preserve hot-code locality.
add_library(eikonal_delayed OBJECT
dirty_nasty_fmm_2d_fd.cpp
dirty_nasty_fmm_3d_fd.cpp
dirty_nasty_fmm_2d_cd2.cpp
dirty_nasty_fmm_3d_cd2.cpp
)
target_compile_definitions(eikonal_delayed PRIVATE EIKONAL_DELAYED_VARIANT=1)
target_sources(eikonal PRIVATE $<TARGET_OBJECTS:eikonal_delayed>)
add_library(eikonal::eikonal ALIAS eikonal)

target_include_directories(eikonal
PUBLIC
"$<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/include>"
"$<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>"
PRIVATE
"${CMAKE_CURRENT_SOURCE_DIR}"
)
target_compile_features(eikonal PUBLIC cxx_std_20)
target_compile_features(eikonal_delayed PRIVATE cxx_std_20)
target_include_directories(eikonal_delayed PRIVATE "${PROJECT_SOURCE_DIR}/include")

foreach(target IN ITEMS eikonal eikonal_delayed)
    if(EIKONAL_BUILD_PYTHON OR BUILD_SHARED_LIBS)
        set_property(TARGET ${target} PROPERTY POSITION_INDEPENDENT_CODE ON)
    endif()
    if(EIKONAL_ENABLE_COMPACT_DIAGNOSTICS OR EIKONAL_BUILD_TESTS OR EIKONAL_BUILD_DIAGNOSTICS)
        target_compile_definitions(${target} PRIVATE EIKONAL_ENABLE_COMPACT_DIAGNOSTICS=1)
    endif()
    if(MSVC)
        target_compile_options(${target} PRIVATE /fp:precise)
    endif()
    if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang" AND NOT MSVC)
        target_compile_options(${target} PRIVATE -fno-fast-math)
        set_source_files_properties(dirty_nasty_fmm_3d_cd2.cpp
            PROPERTIES COMPILE_OPTIONS "-fno-math-errno"
        )
        if(EIKONAL_ENABLE_NATIVE_OPTIMIZATIONS)
            target_compile_options(${target} PRIVATE -march=native)
        endif()
        if(EIKONAL_ENABLE_SANITIZERS)
            target_compile_options(${target} PRIVATE -fsanitize=address,undefined -fno-omit-frame-pointer)
            target_link_options(eikonal INTERFACE -fsanitize=address,undefined)
        endif()
    elseif(EIKONAL_ENABLE_SANITIZERS)
        message(WARNING "Sanitizers are configured only for GCC and Clang")
    endif()
endforeach()
