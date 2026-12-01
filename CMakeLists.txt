cmake_minimum_required(VERSION 3.22)

project(social_force_model VERSION 0.1.0 LANGUAGES CXX)

option(SFM_BUILD_TESTS "Build unit tests" ON)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

add_library(sfm_core
    src/agent.cpp
    src/simulation.cpp
    src/run.cpp
    src/coarse_graining.cpp
    src/field_output.cpp
    src/admissibility.cpp
)

target_include_directories(sfm_core
    PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include
)

target_compile_features(sfm_core PUBLIC cxx_std_20)

if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(sfm_core PRIVATE -Wall -Wextra -Wpedantic -Werror)
endif()

add_executable(sfm_sim src/main.cpp)
target_link_libraries(sfm_sim PRIVATE sfm_core)

if(SFM_BUILD_TESTS)
    enable_testing()
    add_executable(sfm_coarse_graining_test tests/coarse_graining_test.cpp)
    target_link_libraries(sfm_coarse_graining_test PRIVATE sfm_core)
    add_test(NAME coarse_graining COMMAND sfm_coarse_graining_test)
    add_executable(sfm_smoke_test tests/smoke_test.cpp)
    target_link_libraries(sfm_smoke_test PRIVATE sfm_core)
    add_test(NAME smoke COMMAND sfm_smoke_test
        ${CMAKE_CURRENT_SOURCE_DIR}/config/example.toml
        ${CMAKE_CURRENT_SOURCE_DIR}/config/bidirectional_fixed_vector_smoke.toml)
    add_executable(sfm_periodic_test tests/periodic_test.cpp)
    target_link_libraries(sfm_periodic_test PRIVATE sfm_core)
    add_executable(sfm_close_encounter_test tests/close_encounter_test.cpp)
    target_link_libraries(sfm_close_encounter_test PRIVATE sfm_core)
    add_test(NAME close_encounter COMMAND sfm_close_encounter_test)
    add_test(NAME periodic COMMAND sfm_periodic_test
        ${CMAKE_CURRENT_SOURCE_DIR}/config/periodic_counterflow.toml
        ${CMAKE_CURRENT_SOURCE_DIR}/config/unidirectional_periodic.toml)
    find_package(Python3 QUIET COMPONENTS Interpreter)
    if(Python3_Interpreter_FOUND)
        add_test(NAME field_visualisation COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_field_visualisation.py)
        add_test(NAME fluctuation_fields COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_fluctuation_fields.py)
        add_test(NAME field_correlations COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_field_correlations.py)
        add_test(NAME fourier_correlations COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_fourier_correlations.py)
        add_test(NAME field_output COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_field_output.py $<TARGET_FILE:sfm_sim>)
        add_test(NAME lane_analysis COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_lane_analysis.py)
        add_test(NAME periodic_validation COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_periodic_validation.py)
    endif()
endif()
