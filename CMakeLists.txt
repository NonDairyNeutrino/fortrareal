cmake_minimum_required(VERSION 3.24)
project(fortrareal LANGUAGES Fortran)

find_package(MPI REQUIRED COMPONENTS Fortran)

# CUDA Fortran goes in .cuf files, which nvfortran recognizes by name. Passing -cuda
# when compiling would also disable bounds checking in the .f90 files.
add_compile_options("$<$<CONFIG:Debug>:-traceback>")

add_library(parareal src/kinds.f90 app/problem.cuf src/parareal.f90)
target_link_libraries(parareal PUBLIC MPI::MPI_Fortran)
target_link_options(parareal PUBLIC -cuda)

add_executable(fortrareal app/main.f90)
target_link_libraries(fortrareal PRIVATE parareal)
