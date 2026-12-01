#include "oehealth/index.h"

#include <algorithm>
#include <map>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace OEHEALTH {

namespace {

using ResidueKey = std::tuple<std::string, int, std::string>;

ResidueKey residue_key(const AtomRef& atom) {
    return {atom.chain_id, atom.residue_number, atom.insert_code};
}

Severity worse(Severity a, Severity b) { return static_cast<int>(a) < static_cast<int>(b) ? b : a; }

void collect(const AssessmentResult& result, std::vector<LocatedFinding>& out) {
    for (const Finding& finding : result.findings) {
        out.push_back({result.assessment, finding});
    }
    for (const AssessmentResult& child : result.children) {
        collect(child, out);
    }
}

/// The residues a finding counts toward: those of its SUBJECT atoms, and for a
/// RESIDUE finding those of all its atoms. The value is the first atom seen in
/// each residue, which supplies the residue name.
std::map<ResidueKey, AtomRef> counted_residues(const Finding& finding) {
    std::map<ResidueKey, AtomRef> residues;
    for (const AtomRef& atom : finding.atoms) {
        if (atom.role == AtomRole::SUBJECT || finding.kind == FindingKind::RESIDUE) {
            residues.emplace(residue_key(atom), atom);
        }
    }
    return residues;
}

} // namespace

FindingIndex::FindingIndex(const AssessmentResult& result) { collect(result, findings_); }

std::vector<LocatedFinding> FindingIndex::Findings() const { return findings_; }

std::vector<LocatedFinding> FindingIndex::ForAtom(unsigned int atom_idx) const {
    std::vector<LocatedFinding> found;
    for (const LocatedFinding& located : findings_) {
        const auto& atoms = located.finding.atoms;
        if (std::any_of(atoms.begin(), atoms.end(),
                        [atom_idx](const AtomRef& atom) { return atom.atom_idx == atom_idx; })) {
            found.push_back(located);
        }
    }
    return found;
}

std::vector<LocatedFinding> FindingIndex::ForResidue(const std::string& chain_id,
                                                     int residue_number,
                                                     const std::string& insert_code) const {
    const ResidueKey key{chain_id, residue_number, insert_code};
    std::vector<LocatedFinding> found;
    for (const LocatedFinding& located : findings_) {
        const auto& atoms = located.finding.atoms;
        if (std::any_of(atoms.begin(), atoms.end(),
                        [&key](const AtomRef& atom) { return residue_key(atom) == key; })) {
            found.push_back(located);
        }
    }
    return found;
}

std::vector<AtomSeverity> FindingIndex::AtomSeverities() const {
    std::map<unsigned int, AtomSeverity> by_atom;
    for (const LocatedFinding& located : findings_) {
        for (const AtomRef& atom : located.finding.atoms) {
            if (atom.role != AtomRole::SUBJECT) {
                continue;
            }
            const auto [it, inserted] =
                by_atom.emplace(atom.atom_idx, AtomSeverity{atom, located.finding.severity});
            if (!inserted) {
                it->second.severity = worse(it->second.severity, located.finding.severity);
            }
        }
    }
    std::vector<AtomSeverity> severities;
    severities.reserve(by_atom.size());
    for (const auto& entry : by_atom) {
        severities.push_back(entry.second);
    }
    return severities;
}

std::vector<ResidueSeverity> FindingIndex::ResidueSeverities() const {
    std::map<ResidueKey, ResidueSeverity> by_residue;
    for (const LocatedFinding& located : findings_) {
        for (const auto& [key, atom] : counted_residues(located.finding)) {
            const ResidueSeverity entry{atom.chain_id, atom.residue_number, atom.insert_code,
                                        atom.residue_name, located.finding.severity};
            const auto [it, inserted] = by_residue.emplace(key, entry);
            if (!inserted) {
                it->second.severity = worse(it->second.severity, located.finding.severity);
            }
        }
    }
    std::vector<ResidueSeverity> severities;
    severities.reserve(by_residue.size());
    for (const auto& entry : by_residue) {
        severities.push_back(entry.second);
    }
    return severities;
}

} // namespace OEHEALTH
