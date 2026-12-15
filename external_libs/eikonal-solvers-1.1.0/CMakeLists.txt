cmake_minimum_required(VERSION 3.21)

project(eikonal VERSION 1.1.0 LANGUAGES CXX)

include(GNUInstallDirs)

if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
    set(EIKONAL_INSTALL_DEFAULT ON)
else()
    set(EIKONAL_INSTALL_DEFAULT OFF)
endif()

option(EIKONAL_BUILD_EXAMPLES "Build standalone eikonal examples" OFF)
option(EIKONAL_BUILD_TESTS "Build C++ tests" OFF)
option(EIKONAL_BUILD_BENCHMARKS "Build developer benchmarks" OFF)
option(EIKONAL_BUILD_DIAGNOSTICS "Build developer diagnostic executables" OFF)
option(EIKONAL_BUILD_PYTHON "Build optional nanobind Python bindings" OFF)
option(EIKONAL_ENABLE_COMPACT_DIAGNOSTICS "Instrument compact-difference updates" OFF)
option(EIKONAL_ENABLE_NATIVE_OPTIMIZATIONS "Enable local -march=native optimizations" OFF)
option(EIKONAL_ENABLE_SANITIZERS "Enable AddressSanitizer and UndefinedBehaviorSanitizer" OFF)
option(EIKONAL_ENABLE_CLANG_TIDY "Run clang-tidy on eikonal targets" OFF)
option(EIKONAL_INSTALL "Generate install and CMake package rules" ${EIKONAL_INSTALL_DEFAULT})

add_subdirectory(src/core)

if(EIKONAL_BUILD_PYTHON)
    add_subdirectory(bindings/python)
endif()

if(EIKONAL_BUILD_EXAMPLES)
    add_subdirectory(examples)
endif()

if(EIKONAL_BUILD_TESTS)
    include(CTest)
    enable_testing()
    add_subdirectory(tests)
endif()

if(EIKONAL_BUILD_BENCHMARKS)
    add_subdirectory(benchmarks)
endif()

if(EIKONAL_BUILD_DIAGNOSTICS)
    add_subdirectory(diagnostics)
endif()

set(EIKONAL_PROJECT_TARGETS eikonal eikonal_delayed)
foreach(target IN ITEMS
        eikonal_gradient_velocity_2d
        eikonal_constant_velocity_3d
        eikonal_delayed_sources_2d
        eikonal_multiple_sources_2d
        eikonal_parallel_sources_openmp
        eikonal_tests
        eikonal_python_reference
        _eikonal
        eikonal_benchmarks
        eikonal_sources_benchmarks
        dirty_nasty_fmm_profile_driver
        compact_scheme_analysis)
    if(TARGET ${target})
        list(APPEND EIKONAL_PROJECT_TARGETS ${target})
    endif()
endforeach()

if(EIKONAL_ENABLE_CLANG_TIDY)
    find_program(EIKONAL_CLANG_TIDY NAMES clang-tidy REQUIRED)
    foreach(target IN LISTS EIKONAL_PROJECT_TARGETS)
        set_property(TARGET ${target} PROPERTY CXX_CLANG_TIDY "${EIKONAL_CLANG_TIDY};--quiet")
    endforeach()
endif()

if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
    file(GLOB_RECURSE EIKONAL_FORMAT_SOURCES CONFIGURE_DEPENDS
        "${PROJECT_SOURCE_DIR}/bindings/python/*.cpp"
        "${PROJECT_SOURCE_DIR}/include/*.hpp"
        "${PROJECT_SOURCE_DIR}/src/*.cpp"
        "${PROJECT_SOURCE_DIR}/src/*.hpp"
        "${PROJECT_SOURCE_DIR}/examples/*.cpp"
        "${PROJECT_SOURCE_DIR}/tests/*.cpp"
        "${PROJECT_SOURCE_DIR}/benchmarks/*.cpp"
        "${PROJECT_SOURCE_DIR}/diagnostics/*.cpp"
    )

    find_program(EIKONAL_CLANG_FORMAT NAMES clang-format)
    if(EIKONAL_CLANG_FORMAT)
        add_custom_target(format
            COMMAND "${EIKONAL_CLANG_FORMAT}" -i ${EIKONAL_FORMAT_SOURCES}
            COMMENT "Formatting project C++ sources"
            COMMAND_EXPAND_LISTS
            VERBATIM
        )
    endif()

    set(EIKONAL_TIDY_SOURCES
        "${PROJECT_SOURCE_DIR}/src/core/dirty_nasty_fmm.cpp"
        "${PROJECT_SOURCE_DIR}/src/core/dirty_nasty_fmm_2d_cd2.cpp"
        "${PROJECT_SOURCE_DIR}/src/core/dirty_nasty_fmm_2d_fd.cpp"
        "${PROJECT_SOURCE_DIR}/src/core/dirty_nasty_fmm_3d_cd2.cpp"
        "${PROJECT_SOURCE_DIR}/src/core/dirty_nasty_fmm_3d_fd.cpp"
        "${PROJECT_SOURCE_DIR}/src/core/fmm_solver.cpp"
        "${PROJECT_SOURCE_DIR}/src/core/strict_fmm.cpp"
        "${PROJECT_SOURCE_DIR}/src/core/source_initialization.cpp"
    )
    if(EIKONAL_BUILD_EXAMPLES)
        file(GLOB EIKONAL_EXAMPLE_SOURCES CONFIGURE_DEPENDS "${PROJECT_SOURCE_DIR}/examples/*.cpp")
        list(APPEND EIKONAL_TIDY_SOURCES ${EIKONAL_EXAMPLE_SOURCES})
    endif()
    if(EIKONAL_BUILD_TESTS)
        file(GLOB EIKONAL_TEST_SOURCES CONFIGURE_DEPENDS "${PROJECT_SOURCE_DIR}/tests/test_*.cpp")
        list(APPEND EIKONAL_TIDY_SOURCES ${EIKONAL_TEST_SOURCES})
    endif()
    if(EIKONAL_BUILD_BENCHMARKS)
        file(GLOB EIKONAL_BENCHMARK_SOURCES CONFIGURE_DEPENDS
            "${PROJECT_SOURCE_DIR}/benchmarks/*.cpp")
        list(APPEND EIKONAL_TIDY_SOURCES ${EIKONAL_BENCHMARK_SOURCES})
    endif()
    if(EIKONAL_BUILD_DIAGNOSTICS)
        file(GLOB EIKONAL_DIAGNOSTIC_SOURCES CONFIGURE_DEPENDS
            "${PROJECT_SOURCE_DIR}/diagnostics/*.cpp")
        list(APPEND EIKONAL_TIDY_SOURCES ${EIKONAL_DIAGNOSTIC_SOURCES})
    endif()

    find_program(EIKONAL_STANDALONE_CLANG_TIDY NAMES clang-tidy)
    if(EIKONAL_STANDALONE_CLANG_TIDY)
        add_custom_target(tidy
            COMMAND "${CMAKE_COMMAND}"
                    "-DCLANG_TIDY_EXE=${EIKONAL_STANDALONE_CLANG_TIDY}"
                    "-DBINARY_DIR=${CMAKE_BINARY_DIR}"
                    "-DHEADER_FILTER=^${PROJECT_SOURCE_DIR}/(benchmarks|diagnostics|examples|include|src|tests)/"
                    "-DSOURCES=${EIKONAL_TIDY_SOURCES}"
                    -P "${PROJECT_SOURCE_DIR}/cmake/RunClangTidy.cmake"
            COMMENT "Running clang-tidy on enabled project targets"
            VERBATIM
        )
    endif()
endif()

if(EIKONAL_INSTALL)
    include(CMakePackageConfigHelpers)

    install(TARGETS eikonal
        EXPORT eikonalTargets
        ARCHIVE DESTINATION "${CMAKE_INSTALL_LIBDIR}"
        LIBRARY DESTINATION "${CMAKE_INSTALL_LIBDIR}"
        RUNTIME DESTINATION "${CMAKE_INSTALL_BINDIR}"
    )
    install(DIRECTORY include/eikonal DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}")

    configure_package_config_file(
        cmake/eikonalConfig.cmake.in
        "${CMAKE_CURRENT_BINARY_DIR}/eikonalConfig.cmake"
        INSTALL_DESTINATION "${CMAKE_INSTALL_LIBDIR}/cmake/eikonal"
    )
    write_basic_package_version_file(
        "${CMAKE_CURRENT_BINARY_DIR}/eikonalConfigVersion.cmake"
        VERSION "${PROJECT_VERSION}"
        COMPATIBILITY SameMajorVersion
    )

    install(EXPORT eikonalTargets
        FILE eikonalTargets.cmake
        NAMESPACE eikonal::
        DESTINATION "${CMAKE_INSTALL_LIBDIR}/cmake/eikonal"
    )
    install(FILES
        "${CMAKE_CURRENT_BINARY_DIR}/eikonalConfig.cmake"
        "${CMAKE_CURRENT_BINARY_DIR}/eikonalConfigVersion.cmake"
        DESTINATION "${CMAKE_INSTALL_LIBDIR}/cmake/eikonal"
    )
endif()
