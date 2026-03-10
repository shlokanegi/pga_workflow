cmake_minimum_required(VERSION 3.10)
project(DisplayPafAlignments)

# This requires package libcli11-dev.

add_definitions(-std=c++20)

file(GLOB SOURCES *.cpp)

add_executable(DisplayPafAlignments ${SOURCES})
set_target_properties(DisplayPafAlignments PROPERTIES LINK_FLAGS "-static" )


