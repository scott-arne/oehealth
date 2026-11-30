# 2026-11-30: buried_unsatisfied_hbonds partner loop does duplicate work

The partner loop in `src/assessments/buried_unsatisfied_hbonds.cpp` calls
`all_roles` and `hbond_strength` twice for each partner in range and does not
stop at the first standard-strength bond. Results are correct; only run time
is affected (1IGT, about 13,000 atoms, runs within the normal test time).
Compute both once per partner and stop once a standard bond is found.

Source: [docs/hyperpowers/specs/2026-11-28-buried-unsatisfied-hbonds-design.md](docs/hyperpowers/specs/2026-11-28-buried-unsatisfied-hbonds-design.md), docs/hyperpowers/plans/2026-11-29-buried-unsatisfied-hbonds.md, Task 5

# 2026-11-30: nearest_partner_distance ignores which conformer a role belongs to

`nearest_partner_distance` takes a partner's roles as the union over its
conformer views. A histidine nitrogen that donates only in conformer A and
accepts only in conformer B can therefore count as a candidate for an atom
fixed to conformer B even though no shared view has the opposite role. The
hydrogen-bond classification already rejects such pairs; only the reported
distance is affected. Check candidate roles per shared view and add a test
with conformer-dependent histidine roles.

Source: [docs/hyperpowers/specs/2026-11-28-buried-unsatisfied-hbonds-design.md](docs/hyperpowers/specs/2026-11-28-buried-unsatisfied-hbonds-design.md), docs/hyperpowers/plans/2026-11-29-buried-unsatisfied-hbonds.md, Task 5

# 2026-11-30: pin sampled findings for 1A6M and 1IGT

The 1A6M and 1IGT tests in `tests/cpp/test_buried_unsatisfied_hbonds.cpp`
pin aggregate counts only, so a defect that moves findings between atoms
while keeping the totals would pass. Crambin's test pins atom labels and
distances. Hand-check a few findings in each structure against the burial and
hydrogen-bond criteria and assert their labels and tier.

Source: [docs/hyperpowers/specs/2026-11-28-buried-unsatisfied-hbonds-design.md](docs/hyperpowers/specs/2026-11-28-buried-unsatisfied-hbonds-design.md), docs/hyperpowers/plans/2026-11-29-buried-unsatisfied-hbonds.md, Task 5

# 2026-11-30: cosmetic follow-ups from the buried hydrogen-bond fix wave

Three small text fixes: one wrapped line in the alternate-locations doc
comment of `solvent_accessible_areas` in `src/geometry/sasa.h` runs past the
others; the test name `Sasa.BlankTargetUsesCodesFromAnySphere` no longer
describes the rule (far codes add no view); and the ProtOr sentence in the
README's Reference Data section reads awkwardly now that the FreeSASA citation
sits before `lib/src/classifier_protor.c`.

Source: [docs/hyperpowers/specs/2026-11-28-buried-unsatisfied-hbonds-design.md](docs/hyperpowers/specs/2026-11-28-buried-unsatisfied-hbonds-design.md), final review fix wave of docs/hyperpowers/plans/2026-11-29-buried-unsatisfied-hbonds.md
