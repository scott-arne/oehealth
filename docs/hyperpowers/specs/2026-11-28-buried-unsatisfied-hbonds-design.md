# Buried Unsatisfied Hydrogen Bonds: Design

**Outcome:** implemented 2026-11-30 (2026-11-29-buried-unsatisfied-hbonds.md); 12 decisions under docs/hyperpowers/decisions/.

Date: 2026-11-28
Status: approved design

## Goal

A polar atom buried inside a protein that makes no hydrogen bond costs
stability, so a structure that has many is suspect: a misplaced side chain, a
flipped amide, a missing water, or a wrong model. McDonald & Thornton (1994)
found that in well-refined structures (resolution 2.0 Å or better, R-factor
20% or better) 9.5% of buried main-chain NH and 5.1% of buried main-chain CO
make no hydrogen bond under the HBPLUS criteria, that about 1.3% and 1.8%
make none even when the criteria are relaxed to H...A 3.0 Å and 60°, and
that these percentages rise as resolution and R-factor worsen. Buried
Lys NH3+, Arg NH2 and Asp COO- usually form every hydrogen bond they can.
oehealth has no check for this. Its only hydrogen-bond logic is the contact
distance `clashes` uses so that ordinary hydrogen bonds are not reported as
clashes.

This round adds one assessment, `buried_unsatisfied_hbonds`, which reports
each polar atom of a standard residue that is buried and makes no hydrogen
bond, with a higher severity for an atom that makes none even under the
relaxed criteria. It joins the `protein_health` suite.

## Scope

In scope:

- `BuriedUnsatisfiedHBondAssessment` and `BuriedUnsatisfiedHBondOptions`, in
  C++ with SWIG bindings and Python re-exports.
- Private units for per-atom solvent-accessible surface area (SASA), the
  ProtOr radius table, polar-atom typing with calculated hydrogen positions,
  and the hydrogen-bond pair test.
- Adding the assessment to `make_protein_health_suite()`.
- Tests, including FreeSASA per-atom areas as a committed reference file.
- README updates: usage, citations, and how the reference file was made.

Out of scope for this round:

- Ligand polar atoms as assessed atoms (ligand atoms are still partners).
- Asn, Gln and His side-chain flips; occupancy weighting; counting how many
  hydrogen bonds an atom could make beyond the first.
- Sulfur as donor or acceptor (Cys SG, Met SD).
- Adding hydrogens to the molecule or changing it in any way.
- Reports of any kind.

## Decisions

- **One assessment, `buried_unsatisfied_hbonds`, in `protein_health`.**
  `BuriedUnsatisfiedHBondAssessment` is a separate `Assessment` subclass, as
  the existing record "One assessment per check" requires, appended to the
  children of `make_protein_health_suite()` after `cbeta_deviation`.
  Rejected: adding it to `protein_geometry` (that suite holds the first
  round's geometry checks, and its results would change meaning); a suite of
  its own (one check does not need a group); folding it into `clashes`
  (contacts and missing contacts are different findings with different
  options).
- **Assessed atoms are the polar atoms of the 20 standard residues, typed by
  name.** Backbone N (not proline), O and OXT, and the side-chain atoms listed
  under Design. Sulfur is not assessed: its hydrogen bonds are weak, and Cys
  SG is usually in a disulfide or bound to a metal. Rejected: also assessing
  ligand N and O atoms (it needs typing from arbitrary chemistry, and it is a
  separate question about binding poses that can be a separate assessment
  later); including Cys SG and Met SD (findings for disulfide and metal
  sulfur would be noise).
- **An atom is satisfied by one hydrogen bond in any role it has, or by a
  metal.** A donor-and-acceptor atom such as Ser OG is satisfied by donating
  or accepting. An acceptor within `max_metal_distance` (2.8 Å) of a metal
  is satisfied. Rejected: counting capacity, so that one partner cannot
  satisfy several atoms or an atom needs as many bonds as it has hydrogens
  and lone pairs (it needs a global matching, and it changes which atoms make
  zero bonds only in rare cases; McDonald & Thornton also conclude that
  failing to form a second hydrogen bond is not as costly as failing to form
  a first); occupancy weighting
  (oehealth has not used occupancy anywhere).
- **Any atom in the file can be a partner; non-protein N and O act as donor
  and acceptor.** Partners are other protein atoms, waters, ligand atoms, and
  metals (for acceptors). Atoms of standard residues use the typing by name.
  Waters, and N and O atoms in any other residue, may act as donor or
  acceptor, so the check errs toward crediting a hydrogen bond. Rejected:
  protein atoms only (a buried group held by a ligand or a structural water
  would be flagged); protein and ligands without waters (structural waters
  are part of the deposited model); chemistry-based typing of ligand atoms
  (out of scope with ligand assessment).
- **Burial is per-atom SASA by Shrake-Rupley, with waters and hydrogens
  left out, buried at 1.0 Å² or less.** Each assessed atom's sphere carries
  960 points; a point is exposed when no shielding atom's probe-expanded
  sphere covers it. The probe radius is 1.4 Å. Waters stand for solvent and
  do not shield; hydrogens do not shield, so burial does not depend on
  whether the structure has hydrogens. The threshold is a choice, not a
  published value: with 960 points one point on an oxygen's probe sphere is
  about 0.1 Å², so 1.0 Å² is about ten exposed points and one stray point
  does not change the answer. This departs from McDonald & Thornton in two
  ways. They call an atom buried at zero accessibility (Lee & Richards, 1971,
  computed by ACCESS with a 1.4 Å probe), and they compute accessibility for
  each chain alone, without ligands, waters or other chains, because they
  studied hydrogen bonding within a folded chain. Here other chains, ligands
  and metals shield: an atom buried at a chain interface or under a ligand
  has no solvent to bond to, and per-chain burial would call it exposed and
  never test it. Rejected: OESpicoli's accessible surface (a
  surface triangulated on a 0.5 Å grid gives approximate per-atom areas, and
  it adds an OpenEye library the wheel must carry on every platform); an
  occlusion or neighbor-count measure (its thresholds are empirical and would
  be calibrated against SASA anyway); depth below the molecular surface (it
  needs a molecular-surface calculation for a quantity no simpler to explain);
  a threshold of 0 Å², as in the paper (one exposed point would decide the
  answer; `max_buried_sasa` can still be set to 0); per-chain burial, as in
  the paper (interface and ligand-covered atoms would never be tested).
- **Standard residues use ProtOr radii; other atoms use Bondi radii.**
  ProtOr (Tsai et al., 1999) assigns united-atom radii that include the
  attached hydrogens, which suits a calculation that leaves hydrogens out,
  and it is FreeSASA's default, which makes FreeSASA a direct reference. Atoms
  of other residues, ligands and metals, and an atom of a standard residue
  whose name is not in the ProtOr table, take `OEGetBondiVdWRadius`, as
  `clashes` does. Rejected: Bondi radii everywhere (explicit-atom radii
  without the hydrogens underestimate shielding); radii by element alone
  (aromatic and carbonyl carbons would be as large as methyl carbons).
- **Hydrogen bonds use the HBPLUS default criteria.** D...A at most 3.9 Å,
  H...A at most 2.5 Å, and D-H...A, D-A-AA and H-A-AA each at least 90°,
  where AA is each heavy atom bonded to the acceptor (McDonald & Thornton,
  1994, Figure 1 and Methods; the HBPLUS manual). Figure 1 writes the
  D...A limit as "< 3.9 Å"; here every limit is inclusive, as in the rest of
  oehealth, a difference that only matters at exactly 3.9 Å. Rejected: a heavy-atom rule alone, D...A at most
  3.5 Å (it ignores the hydrogen's direction where the file gives it); a
  stricter 3.2 Å and 120° rule (stricter criteria report more unsatisfied
  atoms with no published basis for the extra findings).
- **Donor hydrogens come from the file, else are calculated as HBPLUS does.**
  For each donor: explicit hydrogens when it has them; otherwise calculated
  positions at 1.0 Å, following McDonald & Thornton's Methods: in the plane
  of the donor's neighbors for fixed donors, with the backbone N-H 4° closer
  to CA than to C (after Pauling et al., 1951, as the paper does); for Tyr OH,
  the nearer to the acceptor of the two positions in the ring plane at 110°;
  at the point of the 110° cone closest to the acceptor for Ser OG and Thr
  OG1; and on the donor-acceptor line for waters and non-protein donors. Lys
  NZ and an N-terminal NH3+ also take the closest point on the 110° cone.
  That departs from HBPLUS, which fixes three staggered hydrogens against an
  "arbitrarily chosen" atom: the choice cannot be reproduced, and a group that
  rotates freely gets its best case, as Ser and Thr do. HBPLUS puts NH3+
  hydrogens at 1.01 Å; the 0.01 Å difference is below coordinate error.
  The molecule is never changed. Rejected: requiring explicit hydrogens (most
  PDB entries would be not applicable, and adding hydrogens is out of
  oehealth's scope); heavy atoms only (it throws away the hydrogen positions
  the user said to use when present); optimizing rotatable hydrogens and
  side-chain flips before judging, as Reduce does (it rebuilds half of Reduce
  and conflicts with the record "Clashes are assessed on the atoms as
  given"); three staggered NH3+ hydrogens as HBPLUS places them (the
  reference atom is arbitrary).
- **His roles come from explicit hydrogens, otherwise either; Asn and Gln
  are judged as deposited.** When a hydrogen is bonded to ND1 or NE2, a
  ring N with a hydrogen is a donor and one without is an acceptor; when
  neither ring N has a hydrogen (including a residue whose only hydrogens are
  on carbon), either ring N may act as donor or acceptor, following the
  record "Histidine protonation is inferred from explicit
  hydrogens, and otherwise chosen by best fit". Rejected: testing Asn, Gln
  and His flips as HBPLUS's flip analysis does (a flip changes the model, and
  reporting suspect flips is a different finding that can be added later).
- **Alternate locations use `atom_integrity`'s rule.** Two atoms can be
  present together when either has a blank alternate-location code or both
  have the same code. Atoms that cannot be present together are never
  partners and never shield each other. Each hydrogen-bond test and each SASA
  calculation runs in one conformer view: blank atoms plus the atoms of at
  most one non-blank code, so no test mixes conformer A with conformer B. An
  atom is satisfied when any view satisfies it, and buried only when every
  view buries it; both err toward fewer findings. A code names one
  structure-wide conformer, as in the PDB convention and in `atom_integrity`,
  so A at residue 4 is never combined with B at residue 8. Rejected: an
  occupancy cutoff (oehealth does not use occupancy, and the rule above
  already keeps conformer A away from conformer B); treating each residue's
  alternate sites as independent and combining codes across sites (it
  contradicts `atom_integrity`'s rule, and the combinations grow
  exponentially with the number of sites).
- **Two tiers, after the paper's "highly unsatisfied" atoms: WARNING when no
  hydrogen bond passes even relaxed criteria, INFO when none passes the
  standard criteria but one passes the relaxed ones.** The relaxed criteria
  are H...A at most 3.0 Å and all three angles at least 60°, the limits
  McDonald & Thornton use for their Table 4 list of highly unsatisfied atoms
  (1.3% of buried NH and 1.8% of buried CO in well-refined structures,
  against 9.5% and 5.1% under the standard criteria). D...A stays at 3.9 Å;
  the paper does not say whether it relaxed D...A, so that is a choice. Both
  severities are configurable, as the completeness checks' severity is, and
  the INFO tier leaves the status at PASS; the highly unsatisfied severity
  may not be set below the other. Rejected: WARNING for every atom
  that fails the standard criteria (at the paper's rates nearly every
  structure, including good high-resolution ones, would WARN); INFO for every
  such atom (nothing would separate a near miss from an atom with no partner
  at all); ERROR for buried charged groups (the finding names the residue,
  so a caller can filter Asp, Glu, Lys, Arg and His).
- **The tests rest on FreeSASA, 1IGT's deposited hydrogens, and pinned
  counts.** FreeSASA 2.2.1 per-atom areas, made by a committed script, are a
  reference for the SASA unit; 1IGT's deposited hydrogens test the
  calculated positions; counts on
  1crn, 1A6M and 1IGT are pinned after a sample of findings is checked by
  hand. Rejected: comparing with HBPLUS output (HBPLUS is not available
  here); a wall-clock speed test (timings fail at random on CI).

## Design

### Assessed atoms and roles

| Residue | Atom | Role |
|---|---|---|
| all but PRO | N | donor |
| all | O, OXT | acceptor |
| SER | OG | donor and acceptor |
| THR | OG1 | donor and acceptor |
| TYR | OH | donor and acceptor |
| ASN | OD1 | acceptor |
| ASN | ND2 | donor |
| GLN | OE1 | acceptor |
| GLN | NE2 | donor |
| ASP | OD1, OD2 | acceptor |
| GLU | OE1, OE2 | acceptor |
| LYS | NZ | donor |
| ARG | NE, NH1, NH2 | donor |
| TRP | NE1 | donor |
| HIS | ND1, NE2 | see His roles |

Names are compared after trimming whitespace, as `ResidueInfo::FindAtom`
does. An assessed oxygen that carries an explicit hydrogen also donates
(protonated Asp, Glu or C terminus). His roles: when a hydrogen is bonded to
ND1 or NE2, a ring N bonded to a hydrogen is a donor and one without is an
acceptor; when neither is, each ring N is donor and acceptor. Hydrogens on
the ring carbons do not count.

A proline N is neither assessed nor a partner: in a peptide bond it carries
no hydrogen, and its lone pair is part of the planar peptide bond. An
N-terminal proline N does carry hydrogens; it is left out too, an accepted
false negative for a rare case that would need a placement rule of its own.

Roles that depend on hydrogens (His ring N, and an assessed oxygen that
carries a hydrogen) are decided in each conformer view from the hydrogens
available in that view, so a His with HD1 in conformer A and HE2 in conformer
B has its ND1 as donor in view A and its NE2 as donor in view B.

Partners in standard residues have the roles in the table. Waters (as OEBio's
`OEIsWater` identifies them), and N and O atoms in any other residue, are
donor and acceptor. Metals (`OEAtomBase::IsMetal`) satisfy an acceptor within
`max_metal_distance`. Hydrogens are never partners of their own. Two atoms
within three bonds of each other are never hydrogen-bond partners, as in
`clashes`. The three-bond rule does not apply to metals: a metal within
`max_metal_distance` satisfies an acceptor whether or not the file bonds it
to the acceptor, because a coordination bond is often written as a LINK or
CONECT record (1A6M gives HIS 93 NE2 and its heme iron a LINK record, which
OEChem's default PDB reader does not turn into a bond). A partner, metal or
not, needs finite coordinates and must be compatible with the assessed atom
under the alternate-location rule.

### Burial

SASA is computed only for the assessed atoms. The shielding atoms of an
assessed atom are every heavy atom in the file other than itself and other
than waters, with finite coordinates, available in the view (see Conformer
views). Covalent neighbors shield, as in every SASA method. Each atom's
expanded radius is its radius plus the probe radius. The assessed atom's SASA
is the largest over its views, so it is buried only when it is buried in
every conformer.

The assessed atom's N = 960 points are a golden-section spiral on the unit
sphere, scaled by its expanded radius R and translated to its center c: for
k = 0 to N-1, z = 1 - (2k + 1)/N, r = sqrt(1 - z^2), phi = k * pi * (3 -
sqrt(5)), and the point is c + R * (r cos phi, r sin phi, z). The layout is
fixed, so results are deterministic. A point is covered when its distance to
a shielding atom's center is strictly less than that atom's expanded radius.
The SASA is the number of uncovered points divided by N, times 4 pi R^2.

A uniform grid with a cell size of the largest expanded diameter limits each
point's test to atoms in nearby cells. For protein densities this makes the
cost grow with the number of atoms; a structure with many coincident atoms
can still be slower, which `atom_integrity` reports separately.

Radii: atoms of standard residues take the ProtOr radius for their residue
and atom name, copied from FreeSASA's ProtOr classifier configuration. Every
other atom, and a standard-residue atom whose name the table lacks, takes
`OEGetBondiVdWRadius` of its element; an element for which that returns zero
takes 2.0 Å.

An assessed atom with non-finite coordinates is skipped and not counted
(`atom_integrity` reports it); a shielding atom with non-finite coordinates
is ignored.

### Conformer views

A view is either the blank view or one non-blank alternate-location code c.
In the blank view the available atoms are those with a blank code; in view c
they are those with a blank code or code c. An atom's dependencies decide its
views:

- For a hydrogen-bond test of donor D and acceptor A, the dependencies are D,
  A, every hydrogen bonded to D, every defining atom any hydrogen rule names
  for D, every heavy atom bonded to A, and, when D or A is a His ring N or
  an assessed oxygen, every hydrogen bonded to ND1 or NE2 of that His or to
  that oxygen (they decide its role). For SASA of an assessed atom, they
  are the atom and the shielding atoms whose probe-expanded spheres overlap
  its own (heavy, non-water, finite, other than itself); a code on an atom
  too far away to shield it adds no view.
- If the assessed atom (or D or A) has a non-blank code c, the only view is c.
  Otherwise the views are the non-blank codes found among the dependencies,
  one view each; when there are none, the only view is the blank view.

So a blank acceptor whose carbonyl carbon has conformers A and B is tested
once with the A carbon and once with the B carbon, never with both and never
with neither.

### Hydrogen-bond test

For a donor D, an acceptor A, and A's heavy neighbors AA, a pair is a
hydrogen bond under a criteria set (an H...A limit and an angle limit) when
D...A is at most `max_donor_acceptor_distance` and some hydrogen position H
for D gives H...A at most the set's H...A limit and the angles D-H...A,
D-A-AA and H-A-AA are each at least the set's angle limit, in at least one
of the pair's conformer views. The standard set is
`max_hydrogen_acceptor_distance` and `min_hbond_angle`; the relaxed set is
`relaxed_max_hydrogen_acceptor_distance` and `relaxed_min_hbond_angle`. Both
use the same D...A limit and the same hydrogen positions. Within a view, AA
are the heavy atoms bonded to A that are available in the view; an acceptor
with none (a water oxygen) skips the AA angles.

An assessed atom is satisfied when a pair in one of its roles passes the
standard set, or, for an acceptor, a metal is within `max_metal_distance`.
An unsatisfied atom is weakly bonded when a pair in one of its roles passes
the relaxed set, and highly unsatisfied otherwise.

Hydrogen positions for D in a view, the first rule that applies. Every
defining atom named below must be bonded as stated, have finite coordinates,
and be available in the view; a rule whose defining atoms are not all available,
or whose construction is degenerate (a zero-length vector before
normalizing, compared with a tolerance of 1e-6 Å), does not apply, and the
next rule is tried. All calculated hydrogens are 1.0 Å from D, and unit(v)
is v divided by its length.

1. Explicit hydrogens bonded to D and available in the view: each of them.
2. One-hydrogen fixed donors, with defining atoms X1 and X2 bonded to D:
   backbone N (X1 = C of the preceding residue, bonded to N; X2 = CA),
   TRP NE1 (CD1, CE2), ARG NE (CD, CZ), HIS ND1 (CG, CE1) and HIS NE2 (CD2,
   CE1) when acting as donor. With b = unit(unit(D - X1) + unit(D - X2)), the
   external bisector, H = D + b for every donor but the backbone N. For the
   backbone N, with q = unit(unit(X2 - D) - unit(X1 - D)), which lies in the
   plane and points from the C side toward the CA side,
   H = D + cos(2°) b + sin(2°) q, so the angle C-N-H exceeds CA-N-H by 4°.
   This reads "4° closer to the Cα than the carbonyl C" (McDonald &
   Thornton, Methods) as a 4° difference between the two angles.
3. Planar donors with one carbon neighbor, with C the carbon bonded to D, R a
   second atom bonded to C that fixes the plane, and angle t: ASN ND2
   (C = CG, R = OD1), GLN NE2 (CD, OE1), ARG NH1 (CZ, NE) and ARG NH2
   (CZ, NE) with t = 120°, and TYR OH (CZ, CE1) with t = 110°. With
   a = unit(D - C) and p = unit((R - C) - ((R - C) . a) a), the two
   candidate positions are D + cos(180° - t) a + sin(180° - t) p and
   D + cos(180° - t) a - sin(180° - t) p, so each C-D-H angle is t and both
   lie in the plane of R, C and D. The nitrogens carry both hydrogens. Tyr OH
   carries one, the candidate nearer to A (the first on a tie).
4. Rotatable donors, with X the heavy atom bonded to D: SER OG (X = CB),
   THR OG1 (CB), LYS NZ (CE), and a backbone N with no preceding C bonded to
   it, treated as NH3+ (CA). With a = unit(D - X) and
   w = (A - D) - ((A - D) . a) a, the hydrogen is D + cos(70°) a +
   sin(70°) unit(w): the point at 110° from the D-X bond closest to A. When
   w is degenerate (A on the D-X axis), unit(w) is replaced by unit(a x e),
   where e is the coordinate axis with the smallest absolute component of a
   (the first such axis on a tie).
5. Otherwise (waters, non-protein donors, and donors whose defining atoms are
   unavailable): H = D + unit(A - D), the point on the D-A line.

### `buried_unsatisfied_hbonds` (`BuriedUnsatisfiedHBondAssessment`)

Options (`BuriedUnsatisfiedHBondOptions`):

| Field | Default | Meaning |
|---|---|---|
| `max_buried_sasa` | 1.0 | Å²; an atom at or below it is buried |
| `probe_radius` | 1.4 | Å |
| `max_donor_acceptor_distance` | 3.9 | Å |
| `max_hydrogen_acceptor_distance` | 2.5 | Å |
| `min_hbond_angle` | 90.0 | degrees |
| `relaxed_max_hydrogen_acceptor_distance` | 3.0 | Å |
| `relaxed_min_hbond_angle` | 60.0 | degrees |
| `max_metal_distance` | 2.8 | Å |
| `highly_unsatisfied_severity` | WARNING | severity of `buried_highly_unsatisfied` |
| `unsatisfied_severity` | INFO | severity of `buried_unsatisfied` |

The constructor throws `std::invalid_argument` when a distance or radius is
NaN, infinite, zero or negative; when `max_buried_sasa` is NaN, infinite or
negative (zero is allowed: it buries only atoms with no exposed point); when
`highly_unsatisfied_severity` is less severe than `unsatisfied_severity`
(INFO < WARNING < ERROR), so a highly unsatisfied atom never reports lower
than a weakly bonded one; when `min_hbond_angle` or
`relaxed_min_hbond_angle` is NaN, infinite, or outside (0, 180]; when the
relaxed set is stricter than the standard set
(`relaxed_max_hydrogen_acceptor_distance` below
`max_hydrogen_acceptor_distance`, or `relaxed_min_hbond_angle` above
`min_hbond_angle`); or when either severity is not INFO, WARNING or ERROR.

Each buried, unsatisfied assessed atom gives one finding. A highly
unsatisfied atom has code `buried_highly_unsatisfied` and severity
`highly_unsatisfied_severity`; a weakly bonded one has code
`buried_unsatisfied` and severity `unsatisfied_severity`. Either finding
has the atom as its one
`AtomRef`, `observed` the atom's SASA, `expected` and `deviation` NaN, and a
`nearest_partner_distance` detail holding the distance from the atom to the
nearest candidate partner (omitted when there is none within
`max_donor_acceptor_distance`). Candidate partners are the atoms that could
take the opposite role for one of the atom's roles, and metals for an
acceptor, after the finite-coordinate, alternate-location and three-bond
rules, whatever the hydrogen-bond geometry. The message names the residue, atom and role,
for example `A SER 45 OG (donor and acceptor) is buried (0.0 A^2) and makes
no hydrogen bond, even under relaxed criteria` for a highly unsatisfied atom
and `A SER 45 OG (donor and acceptor) is buried (0.0 A^2) and makes only a
weak hydrogen bond` for a weakly bonded one.

Metrics: `n_polar_atoms`, the assessed atoms with finite coordinates;
`n_buried`, those of them that are buried; `n_unsatisfied`, those buried
atoms that are not satisfied, which equals the number of findings;
`n_highly_unsatisfied`, those of them that are highly unsatisfied, which
equals the number of `buried_highly_unsatisfied` findings. Exposed
atoms are not checked for hydrogen bonds. Status: NOT_APPLICABLE with a message when the
structure has no standard residue; otherwise `status_from_findings` (FAIL
for an ERROR finding, WARN for a WARNING finding, PASS otherwise), as the
other checks with a configurable severity do, so with the defaults only a
highly unsatisfied atom makes the status WARN. Every distance, area and angle
limit is inclusive and compared with `meets_threshold`.

Name `buried_unsatisfied_hbonds`; description "Buried polar atoms of
standard residues that make no hydrogen bond."

### Units and files

- `src/geometry/sasa.{h,cpp}`: Shrake-Rupley SASA for a chosen subset of
  spheres, each sphere carrying its alternate-location code, which decides
  whether two spheres can be present together.
- `src/geometry/neighbor_grid.{h,cpp}`: the uniform grid that SASA and the
  partner search share.
- `src/data/protor_radii.{h,cpp}`: the ProtOr table, a lookup by residue
  and atom name, and the radius rule for any atom (ProtOr, else Bondi, else
  2.0 Å).
- `src/hbond/polar_atoms.{h,cpp}`: typing, roles and calculated hydrogen
  positions.
- `src/hbond/criteria.{h,cpp}`: the pair test.
- `include/oehealth/assessments/buried_unsatisfied_hbonds.h` and
  `src/assessments/buried_unsatisfied_hbonds.cpp`.
- `include/oehealth/oehealth.h` (the umbrella header includes the new
  header), `src/suite.cpp` (the new child, and the `protein_health`
  description gains "buried polar atoms without hydrogen bonds"),
  `swig/oehealth.i`, `python/oehealth/__init__.py`, `CMakeLists.txt`
  (sources), `README.md`.
- Tests: `tests/cpp/test_sasa.cpp`, `tests/cpp/test_sasa_reference.cpp`
  (the radii and the FreeSASA comparison), `tests/cpp/test_polar_atoms.cpp`,
  `tests/cpp/test_hbond_criteria.cpp`,
  `tests/cpp/test_buried_unsatisfied_hbonds.cpp`, registered in
  `tests/cpp/CMakeLists.txt`; the FreeSASA reference files
  `tests/data/freesasa_protor_reference.csv` and
  `tests/data/freesasa_protor_radii.csv` and their generator
  `scripts/generate_freesasa_reference.py`; `tests/cpp/test_protein_suite.cpp` and
  `tests/python/test_protein_health.py` updated.

JSON output needs no change: the result uses the existing fields.

## Testing

- SASA: an isolated atom gives 4π(r+p)² exactly (no point is covered, the
  atom does not shield itself); two overlapping spheres give the analytic
  exposed area within the error 960 points allow; a point exactly on a
  shielding sphere's surface is uncovered; the first and last spiral points
  match the formula; atoms that cannot be present together do not shield
  each other; a blank atom shielded by conformer A alone is exposed when
  conformer B leaves it open (largest SASA over views); a standard-residue atom missing from the ProtOr table takes
  its Bondi radius; the ProtOr radii agree with FreeSASA 2.2.1's built-in
  ProtOr table (`lib/src/classifier_protor.c`, generated from
  `protor.config`) for every entry.
- SASA against FreeSASA. The generator reads 1crn and 1A6M, keeps ATOM
  records of standard residues only (no HETATM, so no waters, heme or
  sulfate), drops hydrogens and every alternate location but blank and A,
  writes that filtered structure, and runs FreeSASA 2.2.1 (Python package,
  installed only in a throwaway virtual environment) on it with the default
  ProtOr classifier, a 1.4 Å probe, and Lee & Richards at 100 slices per
  atom, close to exact. The CSV holds chain, residue number, insertion code,
  residue name, atom name, radius and area for every assessed atom, and its
  header records the FreeSASA version and parameters. The test feeds the SASA
  unit the same filtered atoms with oehealth's radii and requires, for every
  assessed atom, the radius to match the CSV within 1e-6 Å and the area to
  match within 1.5 Å²; the sum over assessed atoms within 1% of the
  reference sum; and every atom whose reference area is 0 to have an area of
  at most 1.0 Å². The 1.5 Å² bound is about 12 sample points: one of the
  960 points on an assessed N or O, whose ProtOr expanded radius is about
  3.0-3.1 Å, is about 0.12 Å². A fully buried atom has no exposed surface
  for any point to sample, so the last bound has no sampling error.
- Hydrogen positions against 1IGT's deposited hydrogens, compared by
  direction (deposited N-H lengths run from 0.94 to 1.00 Å): the angle at D
  between the calculated and the deposited hydrogen, a deposited hydrogen of
  a two-hydrogen donor being matched to the nearer calculated one. For each
  group (backbone N, TRP NE1, ARG NE, ARG NH1 and NH2, ASN ND2, GLN NE2) the
  median angle is at most 5° and the 95th percentile at most 10°; for TYR
  OH, against the nearer candidate, the median is at most 6° and the 95th
  percentile at most 20°. The 95th percentile interpolates linearly between
  order statistics (NumPy's default). Measured with a throwaway script before
  this spec was revised: medians 0.3-3.1° and 95th percentiles 1.0-8.6° for
  the fixed donors, 4.5° and 16.1° for Tyr.
- Hydrogen construction: each rule on constructed geometry with the expected
  coordinates, including the backbone N's 4° difference between C-N-H and
  CA-N-H, Tyr OH taking the candidate nearer to A, and the 110° angle of the
  rotatable rule; each fallback (missing, non-finite, incompatible-altloc and
  collinear defining atoms, A on the rotatable axis) reaching the next rule.
- Criteria: constructed pairs just inside and just outside each distance and
  angle limit of both criteria sets; a pair that passes only the relaxed set;
  an acceptor without heavy neighbors; explicit hydrogens taking
  precedence over calculated ones; an explicit hydrogen, a defining atom and
  an AA atom from an incompatible conformer each being ignored; a blank D
  and A whose acceptor neighbor (and, separately, whose donor's defining
  atoms) exist in conformers A and B, tested once per conformer and never
  mixed.
- Typing: every row of the roles table; His roles with HD1 only, HE2 only,
  both, neither, and with hydrogens only on ring carbons; a His with HD1 in
  conformer A and HE2 in conformer B taking its roles per view; a protonated
  carboxylate donating; an N-terminal proline N not assessed.
- Assessment: pinned metrics on 1crn, 1A6M and 1IGT, set after a sample of
  findings is checked by hand; 1A6M with and without waters (waters can only
  remove findings); 1IGT with and without its hydrogens; constructed cases for
  an alternate-location partner, a metal near an acceptor both with and
  without a bond between them, and NOT_APPLICABLE; `max_buried_sasa` of 0
  accepted and burying
  only atoms with no exposed point;
  a weakly bonded atom giving `buried_unsatisfied` at INFO with status PASS,
  and a highly unsatisfied atom giving `buried_highly_unsatisfied` at
  WARNING with status WARN; `n_unsatisfied` equal to the number of findings
  and `n_highly_unsatisfied` to the number of `buried_highly_unsatisfied`
  findings; `nearest_partner_distance` present and omitted; validation of
  every option, including a relaxed set stricter than the standard set and
  a highly unsatisfied severity below the other.
- Suite: `protein_health`'s child list gains `buried_unsatisfied_hbonds`,
  and its description names the new check.
- Python: the assessment runs, its options read and write by value, and the
  suite includes it.

## References

- McDonald, I.K. & Thornton, J.M. (1994). Satisfying hydrogen bonding
  potential in proteins. J. Mol. Biol. 238, 777-793.
  doi:10.1006/jmbi.1994.1334. Criteria: Methods and Figure 1; hydrogen
  placement: Methods (b); burial: Methods (c); unsatisfied rates: Table 3 and
  Results (b); highly unsatisfied criteria: Table 4.
- Lee, B. & Richards, F.M. (1971). The interpretation of protein structures:
  estimation of static accessibility. J. Mol. Biol. 55, 379-400.
- Shrake, A. & Rupley, J.A. (1973). Environment and exposure to solvent of
  protein atoms. Lysozyme and insulin. J. Mol. Biol. 79, 351-371.
- Tsai, J., Taylor, R., Chothia, C. & Gerstein, M. (1999). The packing
  density in proteins: standard radii and volumes. J. Mol. Biol. 290,
  253-266.
- HBPLUS manual, default criteria and hydrogen placement:
  https://www.uoxray.uoregon.edu/local/manuals/hbplus/hbplus.txt
- Mitternacht, S. (2016). FreeSASA: An open source C library for solvent
  accessible surface area calculations. F1000Research 5, 189.
