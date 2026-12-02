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

# 2026-11-30: draw findings on alternate conformers other than A in 3D

3Dmol.js loads only blank and conformer-A records from PDB text unless its
loader is given an alternate-location option, and cnotebook 4.0.0 does not
pass one. `oehealth.view.show_3d` therefore cannot draw findings on atoms of
conformers B and later, and counts them in its "not drawn" warning. Have
cnotebook pass 3Dmol.js's option for loading every alternate location (in
cnotebook, for molecules added to C3D), then drop the exclusion from
`show_3d` and extend its alternate-location test to conformer B.

Source: [docs/hyperpowers/specs/2026-11-30-finding-locations-design.md](docs/hyperpowers/specs/2026-11-30-finding-locations-design.md), docs/hyperpowers/plans/2026-11-30-finding-locations.md, decision 7 correction

# 2026-11-30: check which bonds depict_2d highlights

The `TestDepict2d` tests in `tests/python/test_view.py` only check that the
ERROR colour appears somewhere in the SVG. A highlight on the wrong bond, or a
wrong atom mapping inside residue A 201, would still pass. Assert which bonds
and atoms carry each colour, for example by matching the highlighted bond
coordinates in the SVG against the stretched C1-C2 and C1-C6 bonds.

Source: [docs/hyperpowers/specs/2026-11-30-finding-locations-design.md](docs/hyperpowers/specs/2026-11-30-finding-locations-design.md), docs/hyperpowers/plans/2026-11-30-finding-locations.md, Task 8

# 2026-11-30: ruff format drift in older Python files

`ruff format --check` fails on the template code at the top of
`python/oehealth/__init__.py` (lines up to about 583: quote style and line
wrapping) and on `tests/python/test_dll_directory.py`. Both failed before the
finding-locations work, whose own lines are formatted. Reformat both in a
separate commit so the check holds across the package.

Source: [docs/hyperpowers/specs/2026-11-30-finding-locations-design.md](docs/hyperpowers/specs/2026-11-30-finding-locations-design.md), docs/hyperpowers/plans/2026-11-30-finding-locations.md, Task 6

# 2026-11-30: show_3d reserves an entry name before adding the molecule

`show_3d` in `python/oehealth/view.py` records the entry name for a viewer
before `add_molecule` runs. If converting or adding the molecule raises, the
name stays reserved, and a retry with the same `name` on the same viewer
reports that it was already added. Record the name only after `add_molecule`
succeeds, or remove it when the add fails.

Source: [docs/hyperpowers/specs/2026-11-30-finding-locations-design.md](docs/hyperpowers/specs/2026-11-30-finding-locations-design.md), docs/hyperpowers/plans/2026-11-30-finding-locations.md, Task 7

# 2026-12-01: oehealth check drops buffered report output on an annotation write failure

When writing the `--annotate` file fails while the report goes to standard
output (`-o -`), `check` handles the error in its standard-output branch and
points standard output at the null device, so report lines still in the
buffer are lost. The message and exit status 2 are correct. Handle annotation
write errors separately from report write errors in `check`'s `except OSError`
block in `python/oehealth/cli/__init__.py`.

Source: [docs/hyperpowers/specs/2026-12-01-command-line-design.md](docs/hyperpowers/specs/2026-12-01-command-line-design.md), docs/hyperpowers/plans/2026-12-01-command-line.md, Task 5

# 2026-12-01: a failed oehealth check run leaves a truncated annotation file

A run that stops on a write error leaves the `--annotate` file empty or
truncated, replacing any earlier file at that path. Writing to a temporary
file beside the target (keeping the `.pdb`/`.cif`/`.oeb`/`.gz` suffix so
OEChem picks the format) and renaming it into place only on success would
keep the earlier file. It would also close the check-then-open symlink race
on `--annotate` that was declined during review. Mind Windows rename
semantics when the target exists.

Source: [docs/hyperpowers/specs/2026-12-01-command-line-design.md](docs/hyperpowers/specs/2026-12-01-command-line-design.md), docs/hyperpowers/plans/2026-12-01-command-line.md, Task 5

# 2026-12-01: summary table rounds large metric values

The `check` summary table formats metrics with `f"{value:g}"` in
`python/oehealth/cli/writers.py`, which keeps 6 significant digits and
switches to exponent form at a million (`1234567` prints as `1.23457e+06`).
The spec asks for values as `to_json` gives them. Print integers as integers
and keep `:g` only for floats, or print the `to_json` value unchanged.

Source: [docs/hyperpowers/specs/2026-12-01-command-line-design.md](docs/hyperpowers/specs/2026-12-01-command-line-design.md), docs/hyperpowers/plans/2026-12-01-command-line.md, final review

# 2026-12-02: rich-click floor admits releases broken with click 8.2

`pyproject.toml` and `python/pyproject.toml` require `click>=8.2` but still
allow `rich-click>=1.8`. rich-click 1.8.0 to 1.8.8 call `make_metavar()`
without a context, which click 8.2 rejects, so `oehealth --help` and usage
errors fail where an old rich-click is pinned. Raise the floor to
`rich-click>=1.8.9` in both files, ideally before the 0.4.0 release.

Source: [docs/hyperpowers/specs/2026-12-01-command-line-design.md](docs/hyperpowers/specs/2026-12-01-command-line-design.md), docs/hyperpowers/plans/2026-12-01-command-line.md, final review re-run

# 2026-12-02: clearer message for a molecule whose result cannot be recorded

When `oehealth.to_json` fails for a molecule (for example a non-UTF-8 chain
id), `check` reports it and exits 2, but the message is the JSON library's
raw text, such as `[json.exception.type_error.316] invalid UTF-8 byte at
index 1: 0x20`, which names neither the field nor the bad byte. Wrap it in a
message that says the result holds text that is not valid UTF-8.

Source: [docs/hyperpowers/specs/2026-12-01-command-line-design.md](docs/hyperpowers/specs/2026-12-01-command-line-design.md), docs/hyperpowers/plans/2026-12-01-command-line.md, final review re-run
