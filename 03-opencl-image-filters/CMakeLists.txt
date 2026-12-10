cmake_minimum_required(VERSION 3.12)
project(opencl_image_filters CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

# OpenCV for camera capture / image loading and display.
find_package(OpenCV REQUIRED)
# OpenCL for the GPU kernels (needs an OpenCL SDK / ICD loader).
find_package(OpenCL REQUIRED)

add_executable(image_filters src/main.cpp)
target_include_directories(image_filters PRIVATE src)
target_link_libraries(image_filters OpenCL::OpenCL ${OpenCV_LIBS})

# The program reads its kernels from kernels/ and its fallback image
# from assets/ relative to the working directory, so copy both next to
# the executable and run it from the build directory:
#   cmake -S . -B build && cmake --build build
#   cd build && ./image_filters
add_custom_command(TARGET image_filters POST_BUILD
  COMMAND ${CMAKE_COMMAND} -E copy_directory
          "${PROJECT_SOURCE_DIR}/kernels" "$<TARGET_FILE_DIR:image_filters>/kernels")
add_custom_command(TARGET image_filters POST_BUILD
  COMMAND ${CMAKE_COMMAND} -E copy_directory
          "${PROJECT_SOURCE_DIR}/assets" "$<TARGET_FILE_DIR:image_filters>/assets")
