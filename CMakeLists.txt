cmake_minimum_required(VERSION 3.24)
project(fortrareal LANGUAGES Fortran)

find_package(MPI REQUIRED COMPONENTS Fortran)

add_executable(fortrareal app/main.f90)
target_link_libraries(fortrareal PRIVATE MPI::MPI_Fortran)
# CUDA Fortran goes in .cuf files, which nvfortran recognizes by name. Passing -cuda
# when compiling would also disable bounds checking in the .f90 files.
target_compile_options(fortrareal PRIVATE "$<$<CONFIG:Debug>:-traceback>")
target_link_options(fortrareal PRIVATE -cuda)
