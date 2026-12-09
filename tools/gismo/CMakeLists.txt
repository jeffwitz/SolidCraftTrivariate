cmake_minimum_required(VERSION 3.16)
project(solidcraft_gismo_xml_audit LANGUAGES CXX)

find_package(PkgConfig REQUIRED)
pkg_check_modules(GISMO REQUIRED IMPORTED_TARGET gismo)

add_executable(gismo_xml_audit geometry_xml_audit.cpp)
target_compile_features(gismo_xml_audit PRIVATE cxx_std_14)
target_link_libraries(gismo_xml_audit PRIVATE PkgConfig::GISMO)
