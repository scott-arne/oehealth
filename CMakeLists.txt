cmake_minimum_required(VERSION 3.16)

if(POLICY CMP0144)
    cmake_policy(SET CMP0144 NEW)
endif()

project(oehealth VERSION 0.3.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

# Options
option(OEHEALTH_BUILD_TESTS "Build tests" ON)
option(OEHEALTH_BUILD_PYTHON "Build Python bindings" ON)
option(OEHEALTH_UNIVERSAL2 "Build universal2 binary for macOS" OFF)
option(OEHEALTH_USE_STABLE_ABI "Use Python stable ABI" ON)

if(APPLE AND OEHEALTH_UNIVERSAL2)
    set(CMAKE_OSX_ARCHITECTURES "x86_64;arm64" CACHE STRING "Build architectures" FORCE)
elseif(APPLE)
    unset(CMAKE_OSX_ARCHITECTURES CACHE)
endif()

if(APPLE AND NOT CMAKE_OSX_DEPLOYMENT_TARGET)
    set(CMAKE_OSX_DEPLOYMENT_TARGET "11.0" CACHE STRING "Minimum macOS version")
endif()

# Dependencies
include(FetchContent)

FetchContent_Declare(
    cmake_openeye
    GIT_REPOSITORY https://github.com/scott-arne/cmake-openeye.git
    # The commit the v1.3.0 tag names, rather than the tag: a lightweight tag can be moved, and
    # a later build would then configure against different code under the same line. A shallow
    # clone can only fetch a named ref, not a bare commit, so this entry alone has no
    # GIT_SHALLOW; do not restore it without turning the pin back into a movable ref.
    GIT_TAG ab79006b14f675928ff080b8b61e12e03b6d7f65
)
FetchContent_MakeAvailable(cmake_openeye)
list(APPEND CMAKE_MODULE_PATH "${cmake_openeye_SOURCE_DIR}")

if(OEHEALTH_BUILD_PYTHON)
    find_package(Python3 COMPONENTS Interpreter Development REQUIRED)
    find_package(SWIG 4.0)
endif()

if(OPENEYE_USE_SHARED)
    find_package(OpenEyePython REQUIRED)
endif()

find_package(OpenEye REQUIRED)

# A Windows DLL is linked through a separate import library, which the openeye-toolkits wheel
# does not ship and cmake-openeye generates from the DLL's export table. Without one the Python
# extension would link nothing of OpenEye, so a shared Windows build stops here instead.
if(OEHEALTH_BUILD_PYTHON AND OPENEYE_USE_SHARED AND WIN32)
    get_target_property(_OEHEALTH_OECHEM_IMPLIB OpenEye::OEChem IMPORTED_IMPLIB)
    if(NOT _OEHEALTH_OECHEM_IMPLIB AND CMAKE_BUILD_TYPE)
        string(TOUPPER "${CMAKE_BUILD_TYPE}" _OEHEALTH_CONFIG)
        get_target_property(_OEHEALTH_OECHEM_IMPLIB OpenEye::OEChem
            IMPORTED_IMPLIB_${_OEHEALTH_CONFIG})
    endif()
    if(NOT _OEHEALTH_OECHEM_IMPLIB)
        message(FATAL_ERROR "OPENEYE_USE_SHARED is ON, but OpenEye::OEChem carries no "
            "IMPORTED_IMPLIB, so the linker has nothing to bind the extension's OpenEye imports "
            "to. cmake-openeye builds one import library per wheel DLL and needs dumpbin and lib "
            "on PATH to do it; configure from a Visual Studio developer environment.")
    endif()
endif()

# nlohmann/json is header-only and used only by src/json.cpp.
FetchContent_Declare(
    nlohmann_json
    GIT_REPOSITORY https://github.com/nlohmann/json.git
    GIT_TAG v3.11.3
    GIT_SHALLOW TRUE
)
FetchContent_MakeAvailable(nlohmann_json)

# Library
set(OEHEALTH_SOURCES
    src/assessment.cpp
    src/assessments/atom_integrity.cpp
    src/assessments/bond_angles.cpp
    src/assessments/bond_lengths.cpp
    src/assessments/buried_unsatisfied_hbonds.cpp
    src/assessments/ca_chirality.cpp
    src/assessments/cbeta_deviation.cpp
    src/assessments/chain_breaks.cpp
    src/assessments/clashes.cpp
    src/assessments/geometry_outliers.cpp
    src/assessments/ligand_bond_lengths.cpp
    src/assessments/ligand_planarity.cpp
    src/assessments/missing_atoms.cpp
    src/assessments/peptide_omega.cpp
    src/assessments/ramachandran.cpp
    src/assessments/valence.cpp
    src/common.cpp
    src/context.cpp
    src/data/engh_huber_2001.cpp
    src/data/allen_1987.cpp
    src/data/protor_radii.cpp
    src/geometry/expected_atoms.cpp
    src/geometry/ideal_cbeta.cpp
    src/geometry/measure.cpp
    src/geometry/neighbor_grid.cpp
    src/geometry/plane_fit.cpp
    src/geometry/sasa.cpp
    src/geometry/targets.cpp
    src/hbond/criteria.cpp
    src/hbond/polar_atoms.cpp
    src/index.cpp
    src/ligand/allen_matcher.cpp
    src/ligand/atom_labels.cpp
    src/ligand/planar_groups.cpp
    src/ligand/small_molecules.cpp
    src/ligand/working_copy.cpp
    src/json.cpp
    src/result.cpp
    src/suite.cpp
)

add_library(oehealth ${OEHEALTH_SOURCES})

set_target_properties(oehealth PROPERTIES POSITION_INDEPENDENT_CODE ON)

target_include_directories(oehealth
    PUBLIC
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
        $<INSTALL_INTERFACE:include>
    PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}/src
)

# OERamachandranAnalysis lives in OEBio, which depends on OEGrid. The
# BUILD_INTERFACE wrapper keeps the header-only json target out of the
# installed export set.
target_link_libraries(oehealth
    PUBLIC
        OpenEye::OEBio
        OpenEye::OEChem
    PRIVATE
        OpenEye::OEQuacpac
        $<BUILD_INTERFACE:nlohmann_json::nlohmann_json>
)

# OpenEye pulls in windows.h, whose wingdi.h defines an ERROR macro that breaks
# Severity::ERROR and Status::ERROR where our own .cpp files name them after
# OpenEye's headers. NOGDI is PRIVATE so downstream targets keep GDI; result.h
# protects itself from the macro.
target_compile_definitions(oehealth PRIVATE $<$<PLATFORM_ID:Windows>:NOGDI>)

# Tests
if(OEHEALTH_BUILD_TESTS)
    enable_testing()
    add_subdirectory(tests)
endif()

# Python bindings
if(OEHEALTH_BUILD_PYTHON AND SWIG_FOUND)
    add_subdirectory(swig)
endif()

# Install
install(TARGETS oehealth
    EXPORT oehealth-targets
    LIBRARY DESTINATION lib
    ARCHIVE DESTINATION lib
)

install(DIRECTORY include/oehealth DESTINATION include)

install(EXPORT oehealth-targets
    FILE OEHEALTHTargets.cmake
    NAMESPACE OEHEALTH::
    DESTINATION lib/cmake/oehealth
)
