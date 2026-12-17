cmake_minimum_required(VERSION 3.20)

if(NOT DEFINED CMAKE_CXX_COMPILER AND NOT DEFINED ENV{CXX})
    find_program(ICPX_EXECUTABLE icpx)
    if(ICPX_EXECUTABLE)
        set(CMAKE_CXX_COMPILER "${ICPX_EXECUTABLE}")
    endif()
endif()

project(AddedMassLaplace CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

set(PRECISION "double" CACHE STRING "Floating-point precision: double or single")
set_property(CACHE PRECISION PROPERTY STRINGS double single)

add_compile_options(-Wall -Wextra -pedantic)

# The default backend uses the Intel MKL interfaces declared in mkl.hpp.
# Another LAPACK implementation can be substituted by overriding these cache
# variables, for example when building with g++ and OpenBLAS.
set(PANEL_LAPACK_SOURCE "${CMAKE_CURRENT_SOURCE_DIR}/src/mkl.cpp" CACHE FILEPATH
    "Source file implementing the LAPACK backend declared in mkl.hpp")
set(PANEL_EXTRA_LIBRARIES "" CACHE STRING
    "Additional libraries required by a non-MKL LAPACK backend")

if(PRECISION STREQUAL "single")
    set(PANEL_PRECISION_DEFINITION PANEL_SINGLE_PRECISION)
elseif(PRECISION STREQUAL "double")
    set(PANEL_PRECISION_DEFINITION "")
else()
    message(FATAL_ERROR "PRECISION must be 'double' or 'single'")
endif()

add_library(panelCore STATIC
    src/addedMassSolver.cpp
    src/field.cpp
    src/laplaceSolver.cpp
    src/logger.cpp
    src/mesh.cpp
    src/panelGeometry.cpp
    src/panelInfluence.cpp
    src/panelSystem.cpp
    src/solverDriver.cpp
    src/tecplotAscii.cpp
    src/tecplotBinary.cpp
    ${PANEL_LAPACK_SOURCE}
)
target_include_directories(panelCore PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/src")
if(PANEL_PRECISION_DEFINITION)
    target_compile_definitions(panelCore PUBLIC ${PANEL_PRECISION_DEFINITION})
endif()
target_link_libraries(panelCore PUBLIC ${PANEL_EXTRA_LIBRARIES})

if(CMAKE_CXX_COMPILER_ID STREQUAL "IntelLLVM")
    target_compile_options(panelCore PUBLIC -qopenmp -qmkl=parallel)
    target_link_options(panelCore PUBLIC -qopenmp -qmkl=parallel)
elseif(CMAKE_CXX_COMPILER_ID STREQUAL "Intel")
    target_compile_options(panelCore PUBLIC -qopenmp -mkl=parallel)
    target_link_options(panelCore PUBLIC -qopenmp -mkl=parallel)
else()
    find_package(OpenMP REQUIRED)
    target_link_libraries(panelCore PUBLIC OpenMP::OpenMP_CXX)
endif()

if(CMAKE_CXX_COMPILER_ID MATCHES "Intel")
    if(DEFINED ENV{MKLROOT})
        target_include_directories(panelCore PUBLIC "$ENV{MKLROOT}/include")
        target_link_options(panelCore PUBLIC "-Wl,-rpath,$ENV{MKLROOT}/lib")
    endif()
    if(DEFINED ENV{CMPLR_ROOT})
        target_link_options(panelCore PUBLIC "-Wl,-rpath,$ENV{CMPLR_ROOT}/lib")
    endif()
endif()

add_executable(AddedMassSolver src/addedMassMain.cpp)
target_link_libraries(AddedMassSolver PRIVATE panelCore)

add_executable(LaplaceSolver src/laplaceMain.cpp src/laplaceBoundaryCondition.cpp)
target_link_libraries(LaplaceSolver PRIVATE panelCore)

add_executable(MeshPreprocess
    src/meshPreprocessMain.cpp
    src/meshPreprocess.cpp
    src/meshPreprocessOrientation.cpp
)

ADD_CUSTOM_TARGET(debug
    COMMAND ${CMAKE_COMMAND} -DCMAKE_BUILD_TYPE=Debug "${CMAKE_SOURCE_DIR}"
    COMMAND ${CMAKE_COMMAND} --build "${CMAKE_BINARY_DIR}" --target all
    COMMENT "Switch CMAKE_BUILD_TYPE to Debug")

ADD_CUSTOM_TARGET(release
    COMMAND ${CMAKE_COMMAND} -DCMAKE_BUILD_TYPE=Release "${CMAKE_SOURCE_DIR}"
    COMMAND ${CMAKE_COMMAND} --build "${CMAKE_BINARY_DIR}" --target all
    COMMENT "Switch CMAKE_BUILD_TYPE to Release")
