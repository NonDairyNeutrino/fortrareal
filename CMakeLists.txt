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

# Order tests, run with: ctest --test-dir build --output-on-failure
# Each test/<name>.f90 checks the integrators on app/problems/<name>.cuf, in
# double precision: -r8 promotes wp, which is why the library is built again.
enable_testing()
foreach(p IN ITEMS oscillator ddo)
  add_library(test_lib_${p} src/kinds.f90 app/problems/${p}.cuf src/integrators.cuf test/order_check.f90)

  set(mod_dir ${CMAKE_CURRENT_BINARY_DIR}/mod/test_${p})
  set_target_properties(test_lib_${p} PROPERTIES Fortran_MODULE_DIRECTORY ${mod_dir})
  target_include_directories(test_lib_${p} PUBLIC ${mod_dir})

  target_compile_options(test_lib_${p} PUBLIC -r8)
  target_link_libraries(test_lib_${p} PUBLIC MPI::MPI_Fortran)
  target_link_options(test_lib_${p} PUBLIC -cuda)

  add_executable(test_${p} test/${p}.f90)
  target_link_libraries(test_${p} PRIVATE test_lib_${p})
  add_test(NAME ${p} COMMAND test_${p})
endforeach()
