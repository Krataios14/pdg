cmake_minimum_required(VERSION 3.16)
project(pdg_package_consumer LANGUAGES CXX)

enable_testing()

find_package(pdg 0.1 CONFIG REQUIRED)

add_executable(pdg_package_consumer main.cpp)
target_link_libraries(pdg_package_consumer PRIVATE pdg::pdg)

add_test(NAME pdg-package-consumer COMMAND pdg_package_consumer)
