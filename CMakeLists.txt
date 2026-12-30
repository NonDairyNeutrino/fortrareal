cmake_minimum_required(VERSION 3.24)
project(fortrareal LANGUAGES Fortran)

find_package(MPI REQUIRED COMPONENTS Fortran)

# CUDA Fortran goes in .cuf files, which nvfortran recognizes by name. Passing -cuda
# when compiling would also disable bounds checking in the .f90 files.
add_compile_options("$<$<CONFIG:Debug>:-traceback>")

# One executable per problem. Every app/problems/<name>.cuf defines `module problem`
# and is found automatically. Build one with: cmake --build build --target <name>
file(GLOB problems CONFIGURE_DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/app/problems/*.cuf)
foreach(file IN LISTS problems)
  cmake_path(GET file STEM p)
  add_library(parareal_${p} src/kinds.f90 ${file} src/parareal.f90 src/integrators.cuf)

  # Every problem produces a problem.mod, so each needs its own module directory
  set(mod_dir ${CMAKE_CURRENT_BINARY_DIR}/mod/${p})
  set_target_properties(parareal_${p} PROPERTIES Fortran_MODULE_DIRECTORY ${mod_dir})
  target_include_directories(parareal_${p} PUBLIC ${mod_dir})

  target_link_libraries(parareal_${p} PUBLIC MPI::MPI_Fortran)
  target_link_options(parareal_${p} PUBLIC -cuda)

  add_executable(${p} app/main.f90)
  target_link_libraries(${p} PRIVATE parareal_${p})
endforeach()
