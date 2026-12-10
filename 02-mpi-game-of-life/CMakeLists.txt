cmake_minimum_required(VERSION 3.12)
project(mpi_game_of_life CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

find_package(MPI REQUIRED)

add_executable(game_of_life src/game_of_life.cpp)
target_link_libraries(game_of_life MPI::MPI_CXX)

# Run from the project root, e.g.:
#   mpirun -np 4 ./build/game_of_life
#   mpirun -np 2 ./build/game_of_life --width 64 --height 64 --generations 200
