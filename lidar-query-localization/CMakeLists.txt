cmake_minimum_required(VERSION 3.25)
# Keep MSVC's compiler probe independent of the debug PDB server.
if(NOT DEFINED CMAKE_TRY_COMPILE_CONFIGURATION)
    set(CMAKE_TRY_COMPILE_CONFIGURATION Release)
endif()
if(NOT DEFINED CMAKE_MSVC_DEBUG_INFORMATION_FORMAT)
    set(CMAKE_MSVC_DEBUG_INFORMATION_FORMAT "$<$<CONFIG:Debug,RelWithDebInfo>:Embedded>")
endif()
project(LiDARQueryLocalization LANGUAGES CXX)

set(EIGEN_INCLUDE_DIR "" CACHE PATH "Directory containing the Eigen/Core header")
if(EIGEN_INCLUDE_DIR)
    if(NOT EXISTS "${EIGEN_INCLUDE_DIR}/Eigen/Core")
        message(FATAL_ERROR "Set EIGEN_INCLUDE_DIR to the directory containing Eigen/Core")
    endif()
    add_library(Eigen3::Eigen INTERFACE IMPORTED)
    target_include_directories(Eigen3::Eigen SYSTEM INTERFACE "${EIGEN_INCLUDE_DIR}")
else()
    find_package(Eigen3 CONFIG REQUIRED)
endif()

add_library(localization_core STATIC
    src/risk_selection/risk_selection.cpp
    src/snail_baseline/comparison.cpp
    src/snail_baseline/filter.cpp
    src/snail_baseline/staged_matching.cpp
    src/snail_reliability/reliability.cpp
    src/snail_rematch/rematch.cpp
)
target_compile_features(localization_core PUBLIC cxx_std_17)
target_include_directories(localization_core PUBLIC
    src/risk_selection
    src/snail_baseline
    src/snail_reliability
    src/snail_rematch
)
target_link_libraries(localization_core PUBLIC Eigen3::Eigen)

add_executable(replay src/snail_reliability/replay.cpp src/snail_reliability/cloud.cpp)
target_link_libraries(replay PRIVATE localization_core)

add_executable(evaluate src/snail_baseline/evaluate.cpp)
target_link_libraries(evaluate PRIVATE localization_core)

include(CTest)
if(BUILD_TESTING)
    add_executable(check_selection src/risk_selection/check_selection.cpp)
    target_link_libraries(check_selection PRIVATE localization_core)
    add_test(NAME selection_math COMMAND check_selection)
endif()

if(MSVC)
    foreach(target IN ITEMS localization_core replay evaluate check_selection)
        if(TARGET ${target})
            target_compile_options(${target} PRIVATE /utf-8 /bigobj)
        endif()
    endforeach()
endif()

