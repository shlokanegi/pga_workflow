cmake_minimum_required(VERSION 3.10)
project(analyzePaf)

add_definitions(-std=c++14)
add_definitions(-ggdb3)
add_definitions(-O0)

set(SOURCES analyzePaf.cpp)

add_executable(analyzePaf ${SOURCES})
set_target_properties(analyzePaf PROPERTIES LINK_FLAGS "-static" )


