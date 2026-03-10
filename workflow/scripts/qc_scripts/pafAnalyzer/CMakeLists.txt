cmake_minimum_required(VERSION 3.10)
project(analyzePaf)

add_definitions(-std=c++14)
add_definitions(-ggdb3)
add_definitions(-O0)

set(SOURCES pafAnalyzer.cpp)

add_executable(pafAnalyzer ${SOURCES})
set_target_properties(pafAnalyzer PROPERTIES LINK_FLAGS "-static" )


