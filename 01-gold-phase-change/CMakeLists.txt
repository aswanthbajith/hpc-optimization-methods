cmake_minimum_required(VERSION 3.12)
project(gold_phase_change CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

add_executable(gold_phase_change src/gold_phase_change.cpp)

# The demo writes trajectory.csv to stdout and snapshots
# (snapshot_start.xyz, snapshot_melting.xyz, snapshot_end.xyz) to the
# working directory, so run it from the project root:
#   ./build/gold_phase_change > trajectory.csv
