add_executable(eikonal_gradient_velocity_2d gradient_velocity_2d.cpp)
target_link_libraries(eikonal_gradient_velocity_2d PRIVATE eikonal::eikonal)

add_executable(eikonal_constant_velocity_3d constant_velocity_3d.cpp)
target_link_libraries(eikonal_constant_velocity_3d PRIVATE eikonal::eikonal)

add_executable(eikonal_multiple_sources_2d multiple_sources_2d.cpp)
target_link_libraries(eikonal_multiple_sources_2d PRIVATE eikonal::eikonal)

find_package(OpenMP QUIET COMPONENTS CXX)
if(OpenMP_CXX_FOUND)
    add_executable(eikonal_parallel_sources_openmp parallel_sources_openmp.cpp)
    target_link_libraries(eikonal_parallel_sources_openmp
        PRIVATE
            eikonal::eikonal
            OpenMP::OpenMP_CXX
    )
else()
    message(STATUS "OpenMP was not found; the parallel source example will not be built")
endif()

add_executable(eikonal_delayed_sources_2d delayed_sources_2d.cpp)
target_link_libraries(eikonal_delayed_sources_2d PRIVATE eikonal::eikonal)
