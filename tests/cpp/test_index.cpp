#include <gtest/gtest.h>

#include "oehealth/oehealth.h"
#include "test_helpers.h"

#include <map>
#include <memory>
#include <string>
#include <vector>

namespace OEHEALTH::test {

namespace {

AtomRef ref(unsigned int atom_idx, int residue_number, AtomRole role = AtomRole::SUBJECT,
            const std::string& insert_code = "") {
    AtomRef atom;
    atom.atom_idx = atom_idx;
    atom.atom_name = "CA";
    atom.residue_name = "ALA";
    atom.chain_id = "A";
    atom.residue_number = residue_number;
    atom.insert_code = insert_code;
    atom.role = role;
    return atom;
}

Finding finding(const std::string& code, Severity severity, std::vector<AtomRef> atoms,
                FindingKind kind = FindingKind::ATOM) {
    Finding result;
    result.code = code;
    result.severity = severity;
    result.atoms = std::move(atoms);
    result.kind = kind;
    return result;
}

std::vector<std::string> codes(const std::vector<LocatedFinding>& found) {
    std::vector<std::string> names;
    for (const LocatedFinding& located : found) {
        names.push_back(located.assessment + ":" + located.finding.code);
    }
    return names;
}

/// Crambin with ARG 10 cut back to CD and residue 25 removed: one missing_atoms
/// finding, whose only atom is ARG 10 N as CONTEXT, and one chain break.
void read_damaged_crambin(OEChem::OEGraphMol& mol) {
    read_crambin(mol);
    for (const char* name : {"CZ", "NH1", "NH2"}) {
        delete_atom(mol, 10, name);
    }
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (OEChem::OEAtomGetResidue(atom).GetResidueNumber() == 25) {
            mol.DeleteAtom(atom);
        }
    }
    OEChem::OEAssignMDLHydrogens(mol);
}

std::vector<unsigned int> atom_indices(const std::vector<AtomSeverity>& severities) {
    std::vector<unsigned int> indices;
    for (const AtomSeverity& entry : severities) {
        indices.push_back(entry.atom.atom_idx);
    }
    return indices;
}

std::vector<int> residue_numbers(const std::vector<ResidueSeverity>& severities) {
    std::vector<int> numbers;
    for (const ResidueSeverity& entry : severities) {
        numbers.push_back(entry.residue_number);
    }
    return numbers;
}

} // namespace

TEST(FindingIndex, FindingsAreDepthFirst) {
    AssessmentResult grandchild;
    grandchild.assessment = "grandchild";
    grandchild.findings = {finding("g", Severity::INFO, {ref(4, 4)})};
    AssessmentResult first;
    first.assessment = "first";
    first.findings = {finding("f", Severity::INFO, {ref(2, 2)})};
    first.children = {grandchild};
    AssessmentResult second;
    second.assessment = "second";
    second.findings = {finding("s", Severity::INFO, {ref(3, 3)})};
    AssessmentResult root;
    root.assessment = "root";
    root.findings = {finding("r", Severity::INFO, {ref(1, 1)})};
    root.children = {first, second};

    const FindingIndex index(root);
    EXPECT_EQ(codes(index.Findings()),
              (std::vector<std::string>{"root:r", "first:f", "grandchild:g", "second:s"}));
}

TEST(FindingIndex, OutlivesTheResult) {
    std::unique_ptr<FindingIndex> index;
    {
        AssessmentResult result;
        result.assessment = "temporary";
        result.findings = {finding("t", Severity::ERROR, {ref(7, 7)})};
        index = std::make_unique<FindingIndex>(result);
    }
    ASSERT_EQ(index->Findings().size(), 1U);
    EXPECT_EQ(index->Findings()[0].finding.atoms[0].atom_idx, 7U);
}

TEST(FindingIndex, CrambinForAtomFindsAPartner) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    const FindingIndex index(make_protein_health_suite()->Run(mol));
    // bond_lengths 2, bond_angles 3, buried_unsatisfied_hbonds 5.
    ASSERT_EQ(index.Findings().size(), 10U);
    EXPECT_EQ(index.Findings()[0].assessment, "bond_lengths");
    EXPECT_EQ(index.Findings()[9].assessment, "buried_unsatisfied_hbonds");
    // CYS 4 O is the PARTNER of the buried SER 6 N and ALA 45 N, and no subject.
    const std::vector<LocatedFinding> found = index.ForAtom(find_atom(mol, 4, "O")->GetIdx());
    ASSERT_EQ(found.size(), 2U);
    EXPECT_EQ(found[0].finding.atoms[0].residue_number, 6);
    EXPECT_EQ(found[1].finding.atoms[0].residue_number, 45);
    // ALA 45 N is the subject of a bond angle and a buried finding, in index
    // order.
    EXPECT_EQ(codes(index.ForAtom(find_atom(mol, 45, "N")->GetIdx())),
              (std::vector<std::string>{"bond_angles:bond_angle_outlier",
                                        "buried_unsatisfied_hbonds:buried_highly_unsatisfied"}));
    EXPECT_TRUE(index.ForAtom(find_atom(mol, 45, "C")->GetIdx()).empty());
}

TEST(FindingIndex, CrambinForResidue) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    const FindingIndex index(make_protein_health_suite()->Run(mol));
    // CYS 4 holds only partner atoms, which ForResidue counts in any role.
    EXPECT_EQ(index.ForResidue("A", 4).size(), 2U);
    EXPECT_EQ(codes(index.ForResidue("A", 45)),
              (std::vector<std::string>{"bond_angles:bond_angle_outlier",
                                        "buried_unsatisfied_hbonds:buried_highly_unsatisfied"}));
    EXPECT_TRUE(index.ForResidue("B", 45).empty());
    EXPECT_TRUE(index.ForResidue("A", 1).empty());
}

TEST(FindingIndex, ForResidueComparesTheInsertionCode) {
    AssessmentResult result;
    result.assessment = "test";
    result.findings = {finding("plain", Severity::INFO, {ref(1, 52)}),
                       finding("inserted", Severity::INFO, {ref(2, 52, AtomRole::SUBJECT, "A")})};
    const FindingIndex index(result);
    EXPECT_EQ(codes(index.ForResidue("A", 52)), (std::vector<std::string>{"test:plain"}));
    EXPECT_EQ(codes(index.ForResidue("A", 52, "A")), (std::vector<std::string>{"test:inserted"}));
    EXPECT_TRUE(index.ForResidue("A", 52, "B").empty());
}

TEST(FindingIndex, SeveritiesCountSubjectsAndResidueFindings) {
    AssessmentResult result;
    result.assessment = "test";
    result.findings = {
        // Atom 1 is a subject twice; the worse severity wins. Atom 2 is context.
        finding("warn", Severity::WARNING, {ref(1, 1), ref(2, 2, AtomRole::CONTEXT)}),
        finding("err", Severity::ERROR, {ref(1, 1)}),
        // A partner's residue is not counted.
        finding("buried", Severity::INFO, {ref(3, 3), ref(9, 9, AtomRole::PARTNER)}),
        // A RESIDUE finding counts its residue even through a CONTEXT atom.
        finding("missing", Severity::WARNING, {ref(5, 5, AtomRole::CONTEXT)}, FindingKind::RESIDUE),
    };
    const FindingIndex index(result);

    const std::vector<AtomSeverity> atoms = index.AtomSeverities();
    EXPECT_EQ(atom_indices(atoms), (std::vector<unsigned int>{1, 3}));
    EXPECT_EQ(atoms[0].severity, Severity::ERROR);
    EXPECT_EQ(atoms[0].atom.role, AtomRole::SUBJECT);
    EXPECT_EQ(atoms[1].severity, Severity::INFO);

    const std::vector<ResidueSeverity> residues = index.ResidueSeverities();
    EXPECT_EQ(residue_numbers(residues), (std::vector<int>{1, 3, 5}));
    EXPECT_EQ(residues[0].severity, Severity::ERROR);
    EXPECT_EQ(residues[0].residue_name, "ALA");
    EXPECT_EQ(residues[0].chain_id, "A");
    EXPECT_EQ(residues[1].severity, Severity::INFO);
    EXPECT_EQ(residues[2].severity, Severity::WARNING);
}

TEST(FindingIndex, ResidueSeveritiesSortByChainNumberAndInsertion) {
    AtomRef b1 = ref(1, 1);
    b1.chain_id = "B";
    AssessmentResult result;
    result.assessment = "test";
    result.findings = {finding("x", Severity::INFO,
                               {b1, ref(2, 10, AtomRole::SUBJECT, "A"), ref(3, 10), ref(4, 2)})};
    const std::vector<ResidueSeverity> residues = FindingIndex(result).ResidueSeverities();
    ASSERT_EQ(residues.size(), 4U);
    EXPECT_EQ(residues[0].residue_number, 2);
    EXPECT_EQ(residues[1].residue_number, 10);
    EXPECT_EQ(residues[1].insert_code, "");
    EXPECT_EQ(residues[2].insert_code, "A");
    EXPECT_EQ(residues[3].chain_id, "B");
}

TEST(FindingIndex, CrambinSeverities) {
    OEChem::OEGraphMol mol;
    read_crambin(mol);
    const FindingIndex index(make_protein_health_suite()->Run(mol));
    const std::vector<AtomSeverity> atoms = index.AtomSeverities();
    // Seven bond and angle atoms (ALA 45 N counted once) and five buried atoms;
    // the partners CYS 4 O, SER 6 O and ASN 46 N are not listed.
    EXPECT_EQ(atom_indices(atoms),
              (std::vector<unsigned int>{33, 47, 66, 67, 69, 166, 167, 204, 205, 206, 260, 261, 269,
                                         304, 313, 314, 317}));
    for (const AtomSeverity& entry : atoms) {
        EXPECT_EQ(entry.severity, Severity::WARNING);
    }
    EXPECT_EQ(residue_numbers(index.ResidueSeverities()),
              (std::vector<int>{6, 8, 10, 23, 29, 37, 39, 44, 45}));
}

TEST(FindingIndex, DamagedCrambinSeveritiesIncludeTheMissingAtomsResidue) {
    OEChem::OEGraphMol mol;
    read_damaged_crambin(mol);
    const FindingIndex index(make_protein_health_suite()->Run(mol));
    const unsigned int arg10_n = find_atom(mol, 10, "N")->GetIdx();
    const std::vector<AtomSeverity> atoms = index.AtomSeverities();
    for (const AtomSeverity& entry : atoms) {
        EXPECT_NE(entry.atom.atom_idx, arg10_n) << "ARG 10 N is only context";
    }
    const std::vector<ResidueSeverity> residues = index.ResidueSeverities();
    EXPECT_EQ(residue_numbers(residues),
              (std::vector<int>{6, 8, 10, 23, 24, 26, 29, 37, 39, 44, 45}));
    std::map<int, Severity> by_number;
    for (const ResidueSeverity& entry : residues) {
        by_number[entry.residue_number] = entry.severity;
    }
    EXPECT_EQ(by_number[10], Severity::WARNING);
    // TYR 29 N is a weak buried atom (INFO), but TYR 29 also has a WARNING angle.
    EXPECT_EQ(by_number[29], Severity::WARNING);
    const unsigned int tyr29_n = find_atom(mol, 29, "N")->GetIdx();
    for (const AtomSeverity& entry : atoms) {
        if (entry.atom.atom_idx == tyr29_n) {
            EXPECT_EQ(entry.severity, Severity::INFO);
        }
    }
}

} // namespace OEHEALTH::test
