cmake_minimum_required(VERSION 3.20)
project(orbit_sim VERSION 0.1.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

option(ORBIT_SIM_SANITIZERS "Enable AddressSanitizer and UndefinedBehaviorSanitizer" OFF)
option(ORBIT_SIM_BUILD_TESTS "Build CTest unit and physics verification tests" ON)

add_library(orbit_sim STATIC
    src/integrator.cpp
    src/diagnostics.cpp
    src/scenarios.cpp
)

target_include_directories(orbit_sim PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR}/include
)

if(MSVC)
    target_compile_options(orbit_sim PUBLIC /W4 /WX)
else()
    target_compile_options(orbit_sim PUBLIC -Wall -Wextra -Wpedantic -Werror)
endif()

if(ORBIT_SIM_SANITIZERS)
    if(MSVC)
        message(WARNING "Sanitizers option is only configured for GCC/Clang")
    else()
        target_compile_options(orbit_sim PUBLIC -fsanitize=address,undefined -fno-omit-frame-pointer)
        target_link_options(orbit_sim PUBLIC -fsanitize=address,undefined)
    endif()
endif()

add_executable(orbit_sim_cli src/cli.cpp)
target_link_libraries(orbit_sim_cli PRIVATE orbit_sim)

if(ORBIT_SIM_BUILD_TESTS)
    enable_testing()
    add_executable(orbit_sim_tests tests/test_orbit_sim.cpp)
    target_link_libraries(orbit_sim_tests PRIVATE orbit_sim)
    add_test(NAME orbit_sim_tests COMMAND orbit_sim_tests)
    add_test(
        NAME orbit_sim_cli_validation
        COMMAND ${CMAKE_COMMAND}
            -DCLI=$<TARGET_FILE:orbit_sim_cli>
            -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_cli.cmake
    )
endif()
