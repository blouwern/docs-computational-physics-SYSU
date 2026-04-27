cmake_minimum_required(VERSION 3.10)
project(MPIExamples)

set(SOURCE_DIR ${CMAKE_CURRENT_SOURCE_DIR}/src)
find_package(MPI REQUIRED)

add_executable(mpimvp ${SOURCE_DIR}/MPIMVP_ms.c)
target_link_libraries(mpimvp MPI::MPI_C)
