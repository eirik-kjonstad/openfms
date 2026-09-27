function(openfms_add_integration_tests openfms_target)
  find_package(Python3 REQUIRED COMPONENTS Interpreter)
  add_test(
    NAME restart.compatibility
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/restart_compat.py"
            "$<TARGET_FILE:${openfms_target}>"
  )
  set_tests_properties(restart.compatibility PROPERTIES LABELS "integration;restart")

  # Loop through tests/ and add all directories with capitalized first letter
  # (note: capitalization is a convention in project for excluding tests)
  file(GLOB OPENFMS_TEST_DIRS
    LIST_DIRECTORIES true
    CONFIGURE_DEPENDS
    "${CMAKE_CURRENT_SOURCE_DIR}/tests/*"
  )

  foreach(OPENFMS_TEST_DIR IN LISTS OPENFMS_TEST_DIRS)
    if(IS_DIRECTORY "${OPENFMS_TEST_DIR}")
      get_filename_component(OPENFMS_TEST_NAME "${OPENFMS_TEST_DIR}" NAME)
      # Only add test for capitalized first letter
      if(OPENFMS_TEST_NAME MATCHES "^[A-Z]") 
        if(OPENFMS_TEST_NAME MATCHES "^ET_" AND NOT OPENFMS_BACKEND STREQUAL "libndi")
          continue()
        endif()

        add_test(
          NAME "${OPENFMS_TEST_NAME}"
          COMMAND "${CMAKE_CURRENT_SOURCE_DIR}/tests/test.sh" "$<TARGET_FILE:${openfms_target}>" "${OPENFMS_TEST_NAME}" test
          WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}"
        )
        set(OPENFMS_TEST_LABELS "integration")
        set(OPENFMS_TEST_ENVIRONMENT)
        if(OPENFMS_TEST_NAME MATCHES "^ET_")
          list(APPEND OPENFMS_TEST_LABELS "libndi")
          list(APPEND OPENFMS_TEST_ENVIRONMENT
            "OMP_NUM_THREADS=1"
            "MKL_NUM_THREADS=1"
          )
        endif()
        if(OPENFMS_TEST_ENVIRONMENT)
          set_tests_properties("${OPENFMS_TEST_NAME}" PROPERTIES
            LABELS "${OPENFMS_TEST_LABELS}"
            ENVIRONMENT "${OPENFMS_TEST_ENVIRONMENT}"
          )
        else()
          set_tests_properties("${OPENFMS_TEST_NAME}" PROPERTIES
            LABELS "${OPENFMS_TEST_LABELS}"
          )
        endif()
      endif()
    endif()
  endforeach()
endfunction()
