cmake_minimum_required(VERSION 3.14)
project(pacscfd LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release)
endif()
set(CMAKE_POSITION_INDEPENDENT_CODE ON)   # -fPIC: serve per il modulo Python (lezione 18)

option(PACSCFD_BUILD_TESTS  "Compila i test C++"      ON)
option(PACSCFD_USE_OPENMP   "Usa OpenMP se disponibile" ON)

# --- nucleo C++ (unica dipendenza: Eigen, gia' incluso) -------------------------------
# header elencati tra i sorgenti: serve a CLion per associarli al target (altrimenti restano rossi)
file(GLOB_RECURSE PACSCFD_HEADERS CONFIGURE_DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/include/*.hpp)
add_library(pacscfd_core STATIC ${PACSCFD_HEADERS}
        src/linsolve.cpp src/quadrature.cpp src/mesh.cpp)
target_include_directories(pacscfd_core PUBLIC
        ${CMAKE_CURRENT_SOURCE_DIR}/include)
# Eigen (solo header) e' incluso in third_party/: nessuna installazione da fare
target_include_directories(pacscfd_core SYSTEM PUBLIC
        ${CMAKE_CURRENT_SOURCE_DIR}/third_party)
target_compile_options(pacscfd_core PRIVATE -Wall -Wextra)
if(PACSCFD_USE_OPENMP)
    find_package(OpenMP)
    if(OpenMP_CXX_FOUND)
        target_link_libraries(pacscfd_core PUBLIC OpenMP::OpenMP_CXX)
    else()
        message(STATUS "OpenMP non trovato: si compila in versione seriale")
    endif()
endif()

if(PACSCFD_BUILD_TESTS)
    enable_testing()
    foreach(t test_algebra test_fem test_gmsh)
        add_executable(${t} tests/${t}.cpp)
        target_link_libraries(${t} PRIVATE pacscfd_core)
        target_compile_definitions(${t} PRIVATE PACSCFD_MESH_DIR="${CMAKE_CURRENT_SOURCE_DIR}/meshes")
        add_test(NAME ${t} COMMAND ${t})
    endforeach()
endif()
