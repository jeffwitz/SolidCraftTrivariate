cmake_minimum_required(VERSION 3.16)
project(solidcraft_gismo_xml_audit LANGUAGES CXX)

find_package(PkgConfig REQUIRED)
pkg_check_modules(GISMO REQUIRED IMPORTED_TARGET gismo)
pkg_check_modules(JSONCPP REQUIRED IMPORTED_TARGET jsoncpp)
find_package(OpenSSL REQUIRED COMPONENTS Crypto)
find_package(Boost REQUIRED)

set(GISMO_SOURCE_DIR "" CACHE PATH "Pinned G+Smo source directory")
set(SCT_GISMO_EXPECTED_SHA "0cf223f37f1ccb367dd7253937cee01c22ef881e")
if(NOT IS_DIRECTORY "${GISMO_SOURCE_DIR}/.git")
    message(FATAL_ERROR "Set GISMO_SOURCE_DIR to the pinned G+Smo checkout")
endif()
execute_process(COMMAND git -C "${GISMO_SOURCE_DIR}" rev-parse HEAD
    OUTPUT_VARIABLE SCT_GISMO_SOURCE_SHA OUTPUT_STRIP_TRAILING_WHITESPACE
    RESULT_VARIABLE SCT_GISMO_GIT_STATUS)
if(NOT SCT_GISMO_GIT_STATUS EQUAL 0 OR NOT SCT_GISMO_SOURCE_SHA STREQUAL SCT_GISMO_EXPECTED_SHA)
    message(FATAL_ERROR "G+Smo source must be pinned at ${SCT_GISMO_EXPECTED_SHA}")
endif()

add_executable(gismo_xml_audit geometry_xml_audit.cpp)
target_compile_features(gismo_xml_audit PRIVATE cxx_std_14)
target_link_libraries(gismo_xml_audit PRIVATE PkgConfig::GISMO)

set(GS_ELASTICITY_SOURCE_DIR "" CACHE PATH "Pinned gsElasticity source directory for the optional pilot")
if(IS_DIRECTORY "${GS_ELASTICITY_SOURCE_DIR}/src")
    get_filename_component(GISMO_OPTIONAL_SOURCE_DIR "${GS_ELASTICITY_SOURCE_DIR}" DIRECTORY)
    add_executable(gismo_elasticity_preflight elasticity_preflight.cpp)
    target_compile_features(gismo_elasticity_preflight PRIVATE cxx_std_14)
    target_include_directories(gismo_elasticity_preflight PRIVATE "${GISMO_OPTIONAL_SOURCE_DIR}")
    target_link_libraries(gismo_elasticity_preflight PRIVATE PkgConfig::GISMO)
endif()

add_executable(fieldcraft_elasticity fieldcraft_elasticity.cpp)
target_compile_features(fieldcraft_elasticity PRIVATE cxx_std_14)
target_include_directories(fieldcraft_elasticity PRIVATE "${Boost_INCLUDE_DIRS}")
target_link_libraries(fieldcraft_elasticity PRIVATE PkgConfig::GISMO PkgConfig::JSONCPP OpenSSL::Crypto)
target_compile_definitions(fieldcraft_elasticity PRIVATE SCT_GISMO_SHA="${SCT_GISMO_SOURCE_SHA}")

if(NOT IS_DIRECTORY "${GS_ELASTICITY_SOURCE_DIR}/src")
    message(FATAL_ERROR "Set GS_ELASTICITY_SOURCE_DIR to the pinned gsElasticity checkout to build the gated mechanics driver")
endif()
get_filename_component(GISMO_OPTIONAL_SOURCE_DIR "${GS_ELASTICITY_SOURCE_DIR}" DIRECTORY)
set(SCT_GSELASTICITY_EXPECTED_SHA "48967e96d7c38ec84df62f6cedae275c11a75570")
execute_process(COMMAND git -C "${GS_ELASTICITY_SOURCE_DIR}" rev-parse HEAD
    OUTPUT_VARIABLE SCT_GSELASTICITY_SOURCE_SHA OUTPUT_STRIP_TRAILING_WHITESPACE
    RESULT_VARIABLE SCT_GSELASTICITY_GIT_STATUS)
if(NOT SCT_GSELASTICITY_GIT_STATUS EQUAL 0 OR NOT SCT_GSELASTICITY_SOURCE_SHA STREQUAL SCT_GSELASTICITY_EXPECTED_SHA)
    message(FATAL_ERROR "gsElasticity source must be pinned at ${SCT_GSELASTICITY_EXPECTED_SHA}")
endif()
target_sources(fieldcraft_elasticity PRIVATE
    fieldcraft_elasticity_solver.cpp
    fieldcraft_pilot_authorization.cpp)
target_include_directories(fieldcraft_elasticity PRIVATE "${GISMO_OPTIONAL_SOURCE_DIR}")
target_compile_definitions(fieldcraft_elasticity PRIVATE
    SCT_SOURCE_ROOT="${PROJECT_SOURCE_DIR}/../.."
    SCT_GSELASTICITY_SHA="${SCT_GSELASTICITY_SOURCE_SHA}")
