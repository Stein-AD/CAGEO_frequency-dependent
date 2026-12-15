cmake_minimum_required(VERSION 3.21)
project(frequency_dependent_smoothing LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

add_subdirectory(external_libs/HDF5_Highfive)
add_subdirectory(external_libs/eikonal-solvers-1.1.0)
find_package(OpenMP REQUIRED COMPONENTS CXX)

# Keep the runtime DLLs next to the executable.
set(runtime_dlls "$<TARGET_FILE:HDF5::HDF5>")
if(MINGW)
    get_filename_component(mingw_bin "${CMAKE_CXX_COMPILER}" DIRECTORY)
    list(APPEND runtime_dlls
        "${mingw_bin}/libgcc_s_seh-1.dll"
        "${mingw_bin}/libstdc++-6.dll"
        "${mingw_bin}/libgomp-1.dll"
        "${mingw_bin}/libwinpthread-1.dll"
    )
endif()
add_custom_target(copy_runtime
    COMMAND ${CMAKE_COMMAND} -E copy_if_different ${runtime_dlls} "${CMAKE_CURRENT_BINARY_DIR}"
    VERBATIM
)

add_library(gaussian_smoothing STATIC
    src/smoothing/Gaussian_smoothing/gaussian_smoothing_3d.cpp
)
target_link_libraries(gaussian_smoothing PUBLIC OpenMP::OpenMP_CXX)

add_executable(frequency_dependent_smoothing
    src/main.cpp
    src/config_parser/config_parser.cpp
    src/smoothing/Lomax_smoothing/Lomax_smoothing_2d.cpp
    src/smoothing/Fresnel_smoothing/Fresnel_smoothing_2d.cpp
    src/smoothing/Gaussian_smoothing/Gaussian_smoothing.cpp
    src/smoothing/smoothing.cpp
)
target_link_libraries(frequency_dependent_smoothing PRIVATE
    HighFive::HighFive eikonal::eikonal gaussian_smoothing
)

add_dependencies(frequency_dependent_smoothing copy_runtime)
