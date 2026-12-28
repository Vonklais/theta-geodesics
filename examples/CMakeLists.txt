cmake_minimum_required(VERSION 3.20)
project(GeodesicExample LANGUAGES CXX)

find_package(ThetaGeodesics CONFIG REQUIRED)
add_executable(point point.cpp)
target_link_libraries(point PRIVATE ThetaGeodesics::theta_geodesics)
enable_testing()
add_test(NAME example COMMAND point)
set_tests_properties(example PROPERTIES PASS_REGULAR_EXPRESSION "0[.]50000000  0[.]60330040  0[.]91865815  1[.]95586525.*1[.]00000000  0[.]75040219  0[.]45065827  1[.]86416469.*1[.]00000000")
