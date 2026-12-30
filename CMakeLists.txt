cmake_minimum_required(VERSION 3.20)
project(ThetaGeodesics LANGUAGES CXX)

include(GNUInstallDirs)
add_library(theta_geodesics INTERFACE)
add_library(ThetaGeodesics::theta_geodesics ALIAS theta_geodesics)
target_compile_features(theta_geodesics INTERFACE cxx_std_17)
target_include_directories(theta_geodesics INTERFACE
    "$<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>"
    "$<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>")

install(DIRECTORY include/theta_geodesics DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}")
install(TARGETS theta_geodesics EXPORT ThetaGeodesics)
install(EXPORT ThetaGeodesics
    FILE ThetaGeodesicsConfig.cmake
    NAMESPACE ThetaGeodesics::
    DESTINATION "${CMAKE_INSTALL_LIBDIR}/cmake/ThetaGeodesics")

option(THETA_TESTS "Build numerical checks" OFF)
option(THETA_JOG "Build the Journal of Geodesy experiments and verify the recorded data" OFF)
option(THETA_REPLAY "Build the paper's batch evaluator" OFF)
option(THETA_MPFR "Also build the 143-bit numerical checks or batch evaluator" OFF)

if(THETA_TESTS)
    enable_testing()
    add_executable(check_geodesic tests/geodesic.cpp)
    target_link_libraries(check_geodesic PRIVATE theta_geodesics)
    add_test(NAME geodesic COMMAND check_geodesic)
    add_executable(check_jacobi tests/jacobi.cpp)
    target_link_libraries(check_jacobi PRIVATE theta_geodesics)
    add_test(NAME jacobi COMMAND check_jacobi)
endif()

if(THETA_JOG)
    enable_testing()
    find_package(Python3 3.10 REQUIRED COMPONENTS Interpreter)
    foreach(program IN ITEMS driver grid arcs stress bench)
        add_executable(jog_${program} paper/article/program/${program}.cpp)
        target_link_libraries(jog_${program} PRIVATE theta_geodesics)
        target_include_directories(jog_${program} PRIVATE include/theta_geodesics)
    endforeach()
    add_executable(jog_ode paper/jog/ode.cpp)
    target_link_libraries(jog_ode PRIVATE theta_geodesics)
    add_executable(jog_middle paper/jog/middle.cpp)
    target_link_libraries(jog_middle PRIVATE theta_geodesics)
    add_test(NAME jog_middle_branch COMMAND jog_middle)
    add_test(NAME jog_taylor
        COMMAND Python3::Interpreter "${CMAKE_CURRENT_SOURCE_DIR}/paper/jog/check_ode.py"
                $<TARGET_FILE:jog_ode> --bs)
    foreach(problem IN ITEMS direct inverse)
        add_test(NAME jog_${problem}
            COMMAND Python3::Interpreter "${CMAKE_CURRENT_SOURCE_DIR}/paper/jog/${problem}/check.py"
                    --driver $<TARGET_FILE:jog_driver>)
    endforeach()
    add_test(NAME jog_timing
        COMMAND Python3::Interpreter "${CMAKE_CURRENT_SOURCE_DIR}/paper/jog/timing/check.py")
endif()

if(THETA_MPFR AND (THETA_TESTS OR THETA_REPLAY))
    find_path(MPREAL_INCLUDE_DIR mpreal.h REQUIRED)
    find_path(MPFR_INCLUDE_DIR mpfr.h REQUIRED)
    find_path(GMP_INCLUDE_DIR gmp.h REQUIRED)
    find_library(MPFR_LIBRARY mpfr REQUIRED)
    find_library(GMP_LIBRARY gmp REQUIRED)
    add_library(theta_mpfr INTERFACE)
    target_link_libraries(theta_mpfr INTERFACE theta_geodesics "${MPFR_LIBRARY}" "${GMP_LIBRARY}")
    target_include_directories(theta_mpfr SYSTEM INTERFACE
        "${MPREAL_INCLUDE_DIR}" "${MPFR_INCLUDE_DIR}" "${GMP_INCLUDE_DIR}")
    if(THETA_TESTS)
        add_executable(check_mpfr tests/mpfr.cpp)
        target_link_libraries(check_mpfr PRIVATE theta_mpfr)
        add_test(NAME mpfr COMMAND check_mpfr)
    endif()
endif()

if(THETA_REPLAY)
    add_executable(replay53 paper/evaluate.cpp)
    target_link_libraries(replay53 PRIVATE theta_geodesics)
    if(THETA_MPFR)
        add_executable(replay143 paper/evaluate.cpp)
        target_compile_definitions(replay143 PRIVATE USE_MPFR)
        target_link_libraries(replay143 PRIVATE theta_mpfr)
    endif()
endif()
