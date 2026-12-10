cmake_minimum_required(VERSION 3.16)
project(solidcraft_gismo_xml_audit LANGUAGES CXX)

find_package(PkgConfig REQUIRED)
pkg_check_modules(GISMO REQUIRED IMPORTED_TARGET gismo)

set(GS_ELASTICITY_SOURCE_DIR "" CACHE PATH "Pinned gsElasticity source directory")
if(NOT IS_DIRECTORY "${GS_ELASTICITY_SOURCE_DIR}/src")
    message(FATAL_ERROR "Set GS_ELASTICITY_SOURCE_DIR to the pinned gsElasticity checkout")
endif()
get_filename_component(GISMO_OPTIONAL_SOURCE_DIR "${GS_ELASTICITY_SOURCE_DIR}" DIRECTORY)

add_executable(gismo_xml_audit geometry_xml_audit.cpp)
target_compile_features(gismo_xml_audit PRIVATE cxx_std_14)
target_link_libraries(gismo_xml_audit PRIVATE PkgConfig::GISMO)

add_executable(gismo_elasticity_preflight elasticity_preflight.cpp)
target_compile_features(gismo_elasticity_preflight PRIVATE cxx_std_14)
target_include_directories(gismo_elasticity_preflight PRIVATE "${GISMO_OPTIONAL_SOURCE_DIR}")
target_link_libraries(gismo_elasticity_preflight PRIVATE PkgConfig::GISMO)

option(SCT_BUILD_MECHANICS "Build the serial G+Smo mechanical job adapter" OFF)
if(SCT_BUILD_MECHANICS)
    pkg_check_modules(JSONCPP REQUIRED IMPORTED_TARGET jsoncpp)
    add_executable(gismo_elasticity elasticity_job.cpp)
    target_compile_features(gismo_elasticity PRIVATE cxx_std_14)
    target_include_directories(gismo_elasticity PRIVATE "${GISMO_OPTIONAL_SOURCE_DIR}")
    target_link_libraries(gismo_elasticity PRIVATE PkgConfig::GISMO PkgConfig::JSONCPP)
endif()
