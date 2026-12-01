include(FetchContent)

FetchContent_Declare(
    googletest
    GIT_REPOSITORY https://github.com/google/googletest.git
    GIT_TAG v1.15.2
    GIT_SHALLOW TRUE
)
FetchContent_MakeAvailable(googletest)

add_executable(oehealth_tests
    test_allen_table.cpp
    test_assessments_geometry.cpp
    test_atom_integrity.cpp
    test_buried_unsatisfied_hbonds.cpp
    test_ca_chirality.cpp
    test_cbeta_deviation.cpp
    test_chain_breaks.cpp
    test_clashes.cpp
    test_context.cpp
    test_error_macro.cpp
    test_expected_atoms.cpp
    test_hbond_criteria.cpp
    test_index.cpp
    test_json.cpp
    test_ligand_bond_lengths.cpp
    test_ligand_planarity.cpp
    test_ligand_suite.cpp
    test_measure.cpp
    test_missing_atoms.cpp
    test_normalization.cpp
    test_peptide_omega.cpp
    test_planar_groups.cpp
    test_polar_atoms.cpp
    test_plane_fit.cpp
    test_protein_suite.cpp
    test_ramachandran.cpp
    test_sasa.cpp
    test_sasa_reference.cpp
    test_reference_data.cpp
    test_result.cpp
    test_allen_matcher.cpp
    test_small_molecules.cpp
    test_suite.cpp
    test_working_copy.cpp
    test_targets.cpp
    test_valence.cpp
)

# Tests reach private headers under src/ (reference tables, variant
# selection, helpers) as well as the public API.
target_include_directories(oehealth_tests
    PRIVATE
        ${PROJECT_SOURCE_DIR}/src
        ${CMAKE_CURRENT_SOURCE_DIR}
)

target_compile_definitions(oehealth_tests
    PRIVATE
        OEHEALTH_TEST_DATA_DIR="${PROJECT_SOURCE_DIR}/tests/data"
        $<$<PLATFORM_ID:Windows>:NOGDI>
)

target_link_libraries(oehealth_tests
    PRIVATE
        oehealth
        nlohmann_json::nlohmann_json
        GTest::gtest_main
)

include(GoogleTest)
gtest_discover_tests(oehealth_tests)
