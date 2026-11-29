cmake_minimum_required(VERSION 3.8)
project(tinynurbs_consumer LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 11)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(BUILD_TESTS OFF CACHE BOOL "Build tinynurbs unit tests")
add_subdirectory(../.. tinynurbs)

add_executable(consumer main.cpp)
target_link_libraries(consumer PRIVATE tinynurbs::tinynurbs)
