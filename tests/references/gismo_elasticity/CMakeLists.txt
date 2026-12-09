cmake_minimum_required(VERSION 3.20)
project(gismo_dof_mapper_audit LANGUAGES CXX)

find_package(PkgConfig REQUIRED)
pkg_check_modules(GISMO REQUIRED IMPORTED_TARGET gismo)

add_executable(gsdof_mapper_audit gsdof_mapper_audit.cpp)
target_compile_features(gsdof_mapper_audit PRIVATE cxx_std_17)
target_link_libraries(gsdof_mapper_audit PRIVATE PkgConfig::GISMO)
