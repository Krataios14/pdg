cmake_minimum_required(VERSION 3.16)

foreach(required_var PDG_BINARY_DIR PDG_SOURCE_DIR PDG_BUILD_CONFIG PDG_GENERATOR)
  if(NOT DEFINED ${required_var} OR "${${required_var}}" STREQUAL "")
    message(FATAL_ERROR "${required_var} is required")
  endif()
endforeach()

set(test_root "${PDG_BINARY_DIR}/package-test")
set(install_dir "${test_root}/install")
set(consumer_build_dir "${test_root}/consumer-build")
file(REMOVE_RECURSE "${test_root}")

execute_process(
  COMMAND "${CMAKE_COMMAND}" --install "${PDG_BINARY_DIR}"
          --prefix "${install_dir}" --config "${PDG_BUILD_CONFIG}"
  RESULT_VARIABLE install_result
  COMMAND_ECHO STDOUT
)
if(NOT install_result EQUAL 0)
  message(FATAL_ERROR "pdg installation failed with exit code ${install_result}")
endif()

set(configure_args
  -S "${PDG_SOURCE_DIR}/tests/package_consumer"
  -B "${consumer_build_dir}"
  -G "${PDG_GENERATOR}"
  "-DCMAKE_BUILD_TYPE=${PDG_BUILD_CONFIG}"
  "-DCMAKE_PREFIX_PATH=${install_dir}"
)
if(DEFINED PDG_GENERATOR_PLATFORM AND NOT "${PDG_GENERATOR_PLATFORM}" STREQUAL "")
  list(APPEND configure_args -A "${PDG_GENERATOR_PLATFORM}")
endif()
if(DEFINED PDG_GENERATOR_TOOLSET AND NOT "${PDG_GENERATOR_TOOLSET}" STREQUAL "")
  list(APPEND configure_args -T "${PDG_GENERATOR_TOOLSET}")
endif()

execute_process(
  COMMAND "${CMAKE_COMMAND}" ${configure_args}
  RESULT_VARIABLE configure_result
  COMMAND_ECHO STDOUT
)
if(NOT configure_result EQUAL 0)
  message(FATAL_ERROR "consumer configuration failed with exit code ${configure_result}")
endif()

execute_process(
  COMMAND "${CMAKE_COMMAND}" --build "${consumer_build_dir}"
          --config "${PDG_BUILD_CONFIG}"
  RESULT_VARIABLE build_result
  COMMAND_ECHO STDOUT
)
if(NOT build_result EQUAL 0)
  message(FATAL_ERROR "consumer build failed with exit code ${build_result}")
endif()

execute_process(
  COMMAND "${CMAKE_CTEST_COMMAND}" -C "${PDG_BUILD_CONFIG}" --output-on-failure
  WORKING_DIRECTORY "${consumer_build_dir}"
  RESULT_VARIABLE test_result
  COMMAND_ECHO STDOUT
)
if(NOT test_result EQUAL 0)
  message(FATAL_ERROR "consumer test failed with exit code ${test_result}")
endif()
