cmake_minimum_required(VERSION 4.2)
project(fast LANGUAGES CXX)
# Target
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)


add_library(fem 
  src/matrix_manager.cc
  src/mesh.cc
  src/shape_functions.cc
  src/tetrahedron.cc
  src/solver.cc
  src/visualizer.cc
  src/polyscope_visualizer.cc
  src/complete_field_evaluators.cc
)

target_include_directories(fem PUBLIC
  ${CMAKE_CURRENT_SOURCE_DIR}/include
)

if(APPLE)
  list(APPEND CMAKE_PREFIX_PATH "/opt/homebrew")
endif()
if(APPLE AND CMAKE_CXX_COMPILER_ID MATCHES "AppleClang")
  execute_process(
    COMMAND brew --prefix libomp
    OUTPUT_VARIABLE LIBOMP_PREFIX
    OUTPUT_STRIP_TRAILING_WHITESPACE
  )

  set(OpenMP_CXX_FLAGS "-Xpreprocessor -fopenmp")
  set(OpenMP_CXX_INCLUDE_DIR "${LIBOMP_PREFIX}/include")
  set(OpenMP_CXX_LIB_NAMES "omp")
  set(OpenMP_omp_LIBRARY "${LIBOMP_PREFIX}/lib/libomp.dylib")
endif()

find_package(gmsh CONFIG REQUIRED)

find_package(OpenMP REQUIRED COMPONENTS CXX)
target_link_libraries(fem PUBLIC OpenMP::OpenMP_CXX)

include(FetchContent)

FetchContent_Declare(
    polyscope
    GIT_REPOSITORY https://github.com/nmwsharp/polyscope.git
    GIT_TAG v2.6.1
    GIT_SHALLOW TRUE
    GIT_SUBMODULES ""
    PATCH_COMMAND git submodule update --init --recursive --depth 1
)
FetchContent_MakeAvailable(polyscope)

# find_package(JPEG REQUIRED)
# target_link_libraries(fast PRIVATE JPEG::JPEG)
target_link_directories(fem PUBLIC
  /opt/homebrew/lib
  /opt/homebrew/opt/jpeg-turbo/lib)
# Link Gmsh
if(TARGET gmsh::shared)
   target_link_libraries(fem PUBLIC gmsh::shared)
elseif(TARGET gmsh::lib)
   target_link_libraries(fem PUBLIC gmsh::lib)
elseif(TARGET gmsh::gmsh)
   target_link_libraries(fem PUBLIC gmsh::gmsh)
else()
   target_include_directories(fem PUBLIC ${GMSH_INCLUDE_DIRS})
   target_link_libraries(fem PUBLIC ${GMSH_LIBRARIES})
endif()

# Link Eigen
find_package(Eigen3 5.0 REQUIRED NO_MODULE)
target_link_libraries(fem PUBLIC Eigen3::Eigen)

# Include tqdm
include(FetchContent)
FetchContent_Declare(tqdm_mraggi
  GIT_REPOSITORY https://github.com/mraggi/tqdm-cpp
  GIT_TAG master  # pin
  GIT_SHALLOW TRUE)
FetchContent_GetProperties(tqdm_mraggi)
if(NOT tqdm_mraggi_POPULATED)
  FetchContent_MakeAvailable(tqdm_mraggi)  # downloads only; no add_subdirectory
endif()
target_include_directories(fem SYSTEM PRIVATE ${tqdm_mraggi_SOURCE_DIR})

# Warnings
if(CMAKE_CXX_COMPILER_ID MATCHES "Clang|AppleClang|GNU")
  target_compile_options(fem PRIVATE -Wall -Wextra -Wpedantic)
elseif(MSVC)
  target_compile_options(fem PRIVATE /W4 /permissive-)
endif()

add_executable(fast src/main.cpp)

target_compile_features(fast PUBLIC cxx_std_20)
set_target_properties(fast PROPERTIES CXX_EXTENSIONS OFF)

target_link_libraries(fast PRIVATE fem polyscope)

# Testing

include(FetchContent)
set(INSTALL_GTEST OFF CACHE BOOL "" FORCE)
FetchContent_Declare(
  googletest
  URL https://github.com/google/googletest/archive/refs/heads/main.zip
)
FetchContent_MakeAvailable(googletest)



enable_testing()

add_executable(fem_tests
    tests/mesh_tests.cc
    tests/matrix_manager_tests.cc
    tests/solver_tests.cc
)

target_link_libraries(fem_tests
    PRIVATE
        fem
        GTest::gtest
        GTest::gtest_main
        GTest::gmock
        GTest::gmock_main
)

add_test(NAME fem_tests COMMAND fem_tests)

if(CMAKE_BUILD_TYPE STREQUAL "Release")
   target_compile_options(fem PRIVATE -O3 -march=native -g -DNDEBUG)
   target_compile_options(fast PRIVATE -O3 -march=native -g -DNDEBUG)
endif()
