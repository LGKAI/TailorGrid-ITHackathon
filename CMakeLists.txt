cmake_minimum_required(VERSION 3.20)
project(TailorGrid VERSION 0.1.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}")
foreach(config DEBUG RELEASE RELWITHDEBINFO MINSIZEREL)
    set(CMAKE_RUNTIME_OUTPUT_DIRECTORY_${config} "${CMAKE_BINARY_DIR}")
endforeach()

find_package(Threads REQUIRED)
include(FetchContent)
# Clipper2 2.0.1: pin the source revision rather than following upstream main.
FetchContent_Declare(clipper2
    GIT_REPOSITORY https://github.com/AngusJohnson/Clipper2.git
    GIT_TAG 21ebba05db8894f0c7217ad35ea518080f324946
    SOURCE_SUBDIR CPP
)
set(CLIPPER2_UTILS OFF CACHE BOOL "" FORCE)
set(CLIPPER2_EXAMPLES OFF CACHE BOOL "" FORCE)
set(CLIPPER2_TESTS OFF CACHE BOOL "" FORCE)
set(CLIPPER2_USINGZ OFF CACHE STRING "" FORCE)
FetchContent_MakeAvailable(clipper2)

add_executable(nfp_clipper_solver cpp/solver/nfp_solver.cpp)
target_link_libraries(nfp_clipper_solver PRIVATE Clipper2 Threads::Threads)
add_executable(solver cpp/solver/baseline_solver.cpp)
target_link_libraries(solver PRIVATE Threads::Threads)
add_executable(checker cpp/checker/main.cpp)
