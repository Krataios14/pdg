cmake_minimum_required(VERSION 3.16)
project(pdg VERSION 0.1.0 LANGUAGES CXX)

include(CMakePackageConfigHelpers)
include(GNUInstallDirs)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

option(PDG_BUILD_TESTS    "Build unit tests"  ON)
option(PDG_BUILD_EXAMPLES "Build examples"    ON)
option(PDG_WARNINGS       "Enable warnings"   ON)

add_library(pdg STATIC
  src/linalg.cpp
  src/socp.cpp
  src/rocket.cpp
  src/lcvx.cpp
  src/scvx.cpp
  src/sim.cpp
  src/mc.cpp
)
add_library(pdg::pdg ALIAS pdg)
target_compile_features(pdg PUBLIC cxx_std_17)
target_include_directories(pdg PUBLIC
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
  $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
)

if(PDG_WARNINGS)
  if(MSVC)
    target_compile_options(pdg PRIVATE /W4)
  else()
    target_compile_options(pdg PRIVATE -Wall -Wextra)
  endif()
endif()

find_package(Threads REQUIRED)
target_link_libraries(pdg PUBLIC Threads::Threads)

if(PDG_BUILD_TESTS)
  enable_testing()
  foreach(t linalg socp lcvx scvx sim)
    add_executable(test_${t} tests/test_${t}.cpp)
    target_link_libraries(test_${t} PRIVATE pdg)
    add_test(NAME ${t} COMMAND test_${t})
  endforeach()

  add_test(NAME package-consumer
    COMMAND ${CMAKE_COMMAND}
      "-DPDG_BINARY_DIR=${CMAKE_BINARY_DIR}"
      "-DPDG_SOURCE_DIR=${CMAKE_SOURCE_DIR}"
      "-DPDG_BUILD_CONFIG=$<CONFIG>"
      "-DPDG_GENERATOR=${CMAKE_GENERATOR}"
      "-DPDG_GENERATOR_PLATFORM=${CMAKE_GENERATOR_PLATFORM}"
      "-DPDG_GENERATOR_TOOLSET=${CMAKE_GENERATOR_TOOLSET}"
      -P "${CMAKE_SOURCE_DIR}/cmake/test_package.cmake"
  )
endif()

if(PDG_BUILD_EXAMPLES)
  foreach(e 3dof_mars 6dof_landing monte_carlo)
    add_executable(ex_${e} examples/ex_${e}.cpp)
    target_link_libraries(ex_${e} PRIVATE pdg)
  endforeach()
endif()

set(PDG_INSTALL_CMAKEDIR "${CMAKE_INSTALL_LIBDIR}/cmake/pdg")

install(TARGETS pdg
  EXPORT pdgTargets
  ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
  LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
  RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
  INCLUDES DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}
)
install(DIRECTORY include/pdg DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})

configure_package_config_file(
  cmake/pdgConfig.cmake.in
  "${CMAKE_CURRENT_BINARY_DIR}/pdgConfig.cmake"
  INSTALL_DESTINATION "${PDG_INSTALL_CMAKEDIR}"
)
write_basic_package_version_file(
  "${CMAKE_CURRENT_BINARY_DIR}/pdgConfigVersion.cmake"
  VERSION ${PROJECT_VERSION}
  COMPATIBILITY SameMajorVersion
)

install(EXPORT pdgTargets
  FILE pdgTargets.cmake
  NAMESPACE pdg::
  DESTINATION "${PDG_INSTALL_CMAKEDIR}"
)
install(FILES
  "${CMAKE_CURRENT_BINARY_DIR}/pdgConfig.cmake"
  "${CMAKE_CURRENT_BINARY_DIR}/pdgConfigVersion.cmake"
  DESTINATION "${PDG_INSTALL_CMAKEDIR}"
)
