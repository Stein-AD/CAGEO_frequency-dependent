if(NOT DEFINED CLANG_TIDY_EXE)
    message(FATAL_ERROR "CLANG_TIDY_EXE is not set")
endif()

if(NOT DEFINED BINARY_DIR)
    message(FATAL_ERROR "BINARY_DIR is not set")
endif()

if(NOT DEFINED HEADER_FILTER)
    message(FATAL_ERROR "HEADER_FILTER is not set")
endif()

if(NOT DEFINED SOURCES)
    message(FATAL_ERROR "SOURCES is not set")
endif()

foreach(source IN LISTS SOURCES)
    message(STATUS "clang-tidy: ${source}")
    execute_process(
        COMMAND "${CLANG_TIDY_EXE}" --quiet --system-headers=false
                "--header-filter=${HEADER_FILTER}" -p "${BINARY_DIR}" "${source}"
        RESULT_VARIABLE tidy_result
        OUTPUT_VARIABLE tidy_stdout
        ERROR_VARIABLE tidy_stderr
    )

    foreach(output IN ITEMS tidy_stdout tidy_stderr)
        set(filtered_output "${${output}}")
        string(REGEX REPLACE "(^|\n)[0-9]+ warnings generated\\.\n?" "\\1"
            filtered_output "${filtered_output}")
        string(REGEX REPLACE "\n$" "" filtered_output "${filtered_output}")
        if(NOT filtered_output STREQUAL "")
            message("${filtered_output}")
        endif()
    endforeach()

    if(NOT tidy_result EQUAL 0)
        message(FATAL_ERROR "clang-tidy failed for ${source}")
    endif()
endforeach()
