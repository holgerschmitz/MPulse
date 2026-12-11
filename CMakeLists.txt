cmake_minimum_required(VERSION 3.12)
cmake_policy(VERSION 3.12)

# set the project name
project(mpulse)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

set(MPI_CXX_SKIP_MPICXX TRUE)

find_package(MPI COMPONENTS CXX)
find_package(HDF5 COMPONENTS C)
find_package(Kokkos CONFIG)
find_package(Boost REQUIRED)
find_package(Schnek REQUIRED)

if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

set(CMAKE_CXX_FLAGS "-Wall -Wextra")
set(CMAKE_CXX_FLAGS_DEBUG "-g")
set(CMAKE_CXX_FLAGS_RELEASE "-O3")

# add the executable
add_executable(mpulse
    src/mpulse.cpp
    huerto/electromagnetics/em_fields.cpp
    huerto/maths/random.cpp
    huerto/maths/functions/core.cpp
    huerto/simulation/task.cpp
)

target_compile_features(mpulse PUBLIC cxx_std_17)

target_compile_options(mpulse PRIVATE
  -Wall -Wextra
)

target_link_libraries(mpulse
  PUBLIC
    Boost::boost
    schnek
)

if(MPI_CXX_FOUND)
  target_link_libraries(mpulse PUBLIC MPI::MPI_CXX)
endif()

if(HDF5_FOUND)
  target_link_libraries(mpulse PUBLIC HDF5::HDF5)
endif()

function(mpulse_mark_kokkos_target target_name)
  if(Kokkos_FOUND AND Kokkos_COMPILE_LANGUAGE)
    set_property(TARGET ${target_name} PROPERTY
      ${Kokkos_COMPILE_LANGUAGE}_ARCHITECTURES
      ${Kokkos_${Kokkos_COMPILE_LANGUAGE}_ARCHITECTURES}
    )

    set_property(TARGET ${target_name} PROPERTY
      ${Kokkos_COMPILE_LANGUAGE}_STANDARD
      ${Kokkos_${Kokkos_COMPILE_LANGUAGE}_STANDARD}
    )
  endif()
endfunction()

if(Kokkos_FOUND)
  message(STATUS "Kokkos_VERSION = ${Kokkos_VERSION}")
  message(STATUS "Kokkos_DIR = ${Kokkos_DIR}")
  message(STATUS "Kokkos_COMPILE_LANGUAGE = ${Kokkos_COMPILE_LANGUAGE}")
  message(STATUS "Kokkos_CUDA_ARCHITECTURES = ${Kokkos_CUDA_ARCHITECTURES}")
  message(STATUS "Kokkos_CUDA_STANDARD = ${Kokkos_CUDA_STANDARD}")
  message(STATUS "CMAKE_CUDA_ARCHITECTURES = ${CMAKE_CUDA_ARCHITECTURES}")

  target_link_libraries(mpulse PUBLIC Kokkos::kokkos)
  target_compile_definitions(mpulse PUBLIC KOKKOS_DEPENDENCE)

  message(STATUS "Kokkos_COMPILE_LANGUAGE = ${Kokkos_COMPILE_LANGUAGE}")

  if(Kokkos_COMPILE_LANGUAGE)
    enable_language(${Kokkos_COMPILE_LANGUAGE})

    set_source_files_properties(
      src/mpulse.cpp
      huerto/electromagnetics/em_fields.cpp
      PROPERTIES LANGUAGE ${Kokkos_COMPILE_LANGUAGE}
    )
  endif()
  mpulse_mark_kokkos_target(mpulse)
endif()

IF (NOT DEFINED DIMENSION)
    SET(DIMENSION 3)
ENDIF()

IF(DIMENSION EQUAL 1)
    add_definitions(-DHUERTO_ONE_DIM)
ELSEIF(DIMENSION EQUAL 2)
    add_definitions(-DHUERTO_TWO_DIM)
ELSE()
    add_definitions(-DHUERTO_THREE_DIM)
ENDIF()