# CMakeLists.txt
  
# 1. Set the minimum required version of CMake and define the project.  
cmake_minimum_required(VERSION 3.10)
#    This also enables the Fortran language.
project(FVM2DProject Fortran)

# 3. Create a library target for our module.  
#    This allows other targets (like executables) to link against it.  
#    CMake will automatically compile this first. 
add_library(fvm_modules src/constants.f90 src/derived_types.f90 src/functions.f90 src/subroutines.f90 src/tridiagonal.f90)
target_include_directories(fvm_modules PUBLIC $<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}>)

add_executable(fvm2d_app src/main_FVM.f90)

target_link_libraries(fvm2d_app PRIVATE fvm_modules)
# add_library(derivedTypes src/deived_types.f90)
# target_include_directories(derivedTypes PUBLIC $<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}>)

# add_library(functions src/functions.f90)
# target_include_directories(functions PUBLIC $<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}>)
# add_library(subroutines src/subroutines.f90)
# target_include_directories(subroutines PUBLIC $<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}>)
# add_library(tridiagonal src/tridiagonal.f90)
# target_include_directories(tridiagonal PUBLIC $<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}>)


# add_executable(FVM2D src/main_FVM.f90)

# target_link_libraries(FVM2D PRIVATE constants)

# if(CMAKE_Fortran_COMPILER_ID MATCHES "GNU")
#     set(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS} -ffree-form -std=f2088")
# endif()