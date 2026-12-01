# Change Log

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog 1.1.0](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added

- Add typed Gamma representations, compressed symmetric powers, fixed-tensor bases, and polynomial intertwiner bases in `spgrep.symmetry.polynomial`, including direct and reciprocal fractional coordinates.
- Add `CrystalFrame`, `SpaceGroupContext`, and `WaveVector` in `spgrep.symmetry.context` for validated primitive space-group operations, direct and reciprocal coordinates, translation carries, and Bloch labels.

## v0.9.0 (1 Dec. 2026)

### Changed

- Require Python 3.11 or later. Python 3.10 is no longer supported ([#389](https://github.com/spglib/spgrep/issues/389)).
- Add `moyopy>=0.22` as a dependency. It replaces spglib as the symmetry backend ([#389](https://github.com/spglib/spgrep/issues/389)).
- `get_pointgroup_chain_generators` identifies the point group with `moyopy.PointGroup` instead of `spglib.get_pointgroup`. The new table `spgrep.symmetry.pointgroup.arithmetic_crystal_classes` maps each of the 73 arithmetic crystal classes to a tabulated point group ([#389](https://github.com/spglib/spgrep/issues/389)).
- `spgrep.utils.get_symmetry_from_hall_number` and `spgrep.symmetry.transform.get_primitive_transformation_matrix` read moyopy's Hall-symbol database instead of spglib's. `get_symmetry_from_hall_number` returns the same operations as before, in a different order for 273 of the 530 Hall numbers ([#389](https://github.com/spglib/spgrep/issues/389)).
- `get_spacegroup_irreps` and `get_spacegroup_spinor_irreps` search symmetry operations with moyopy instead of spglib. The returned operations are the same set in a different order, and a failed search raises `ValueError` ([#389](https://github.com/spglib/spgrep/issues/389)).

### Removed

- Remove the dependency on spglib. spgrep no longer imports it, and no longer sets `spglib.error.OLD_ERROR_HANDLING` at import ([#389](https://github.com/spglib/spgrep/issues/389)).

### Fixed

- `method="Neto"` no longer fails with `LinAlgError: Singular matrix` or `ValueError: Failed to match with tabulated point groups.` for space groups given in a primitive basis other than the conventional one ([#383](https://github.com/spglib/spgrep/issues/383)).
- `get_spacegroup_spinor_irreps` with `magmoms` no longer fails with `IndexError: boolean index did not match indexed array` for type-II and type-IV magnetic space groups, where an anti-linear operation shares its rotation with a linear one. `unique_primitive_symmetry` takes an optional `time_reversals` to keep such operations apart.
- `get_spacegroup_irreps_from_primitive_symmetry` no longer fails with `ValueError: Given representation is not irreducible: indicator=2` at k-points where $2\mathbf{k}$ is not a reciprocal lattice vector, when translations are given with other lattice-vector offsets. `enumerate_small_representations` returns the indicator 0 at such k-points.
- `get_spacegroup_irreps` and `get_spacegroup_spinor_irreps` take the primitive cell from the symmetry search instead of assuming that the given cell is the conventional cell of the standard setting. Structures in a primitive cell of a centered lattice, in rhombohedral axes, or in another non-standard setting no longer fail with `ValueError: Should specify a matrix group.` or return a little group that is not the stabilizer of the k-point ([#389](https://github.com/spglib/spgrep/issues/389)).

## v0.8.2 (30 Nov. 2026)

### Fixed

- Physically irreducible representations no longer fail with `AssertionError: T is not square root of intertwiner.` when the complex irrep is already real, as for Pnnn at $\mathbf{k} = (0, 0, 1/2)$ with `method="Neto"` ([#381](https://github.com/spglib/spgrep/issues/381)).
- `get_spacegroup_spinor_irreps_from_primitive_symmetry` no longer rejects type-IV magnetic space groups with `ValueError: Specify symmetry operations in primitive cell!`. The primitive-cell check now ignores anti-translations, as `get_magnetic_spacegroup_coreps_from_primitive_symmetry` does ([#382](https://github.com/spglib/spgrep/issues/382)).

## v0.8.1 (28 Nov. 2026)

### Added

- Project logo (`docs/_static/logo.svg`, `logo-dark.svg`, `icon.svg`), shown in the README and the documentation header, and used as the docs favicon.

### Fixed

- Little groups of magnetic space groups now contain an anti-unitary operation $S\theta$ exactly when $S^{\top}\mathbf{k} \equiv -\mathbf{k}$. The nonsymmorphic factor system of co-representations uses the same signed residual, which changes the result at TRIM points with nonsymmorphic anti-unitary operations.
- Co-representations with Wigner indicator $-1$ now use two identical copies of the irrep in their unitary blocks, matching the basis of their anti-unitary block. Previously the second block held the conjugated irrep.

## v0.8.0 (12 Oct. 2026)

### Changed

- Speed up irrep extraction from commuting matrices by using sorted eigenspaces, batched character comparisons, and matrix multiplication ([#352](https://github.com/spglib/spgrep/pull/352)).
- Speed up ordinary and magnetic Cayley-table construction with batched matrix products and indexed operation lookup ([#353](https://github.com/spglib/spgrep/pull/353)).
- Speed up spinor factor-system construction with batched SU(2) products and sign comparisons ([#354](https://github.com/spglib/spgrep/pull/354)).
- Speed up nonsymmorphic factor-system construction with batched reciprocal-space residuals and phase factors ([#355](https://github.com/spglib/spgrep/pull/355)).
- Speed up random-method irrep enumeration by extracting regular-representation nonzero entries in bulk. Empty regular representations now raise `ValueError` ([#356](https://github.com/spglib/spgrep/pull/356)).

### Added

- Reproducible benchmarks for irrep extraction, Cayley tables, and public irrep calls, with a [performance comparison against v0.7.0](development/performance-v0.8.0.md).

## v0.7.0 (23 Aug. 2026)

### Changed

- Speed up point-subgroup enumeration by avoiding duplicate traversal work and replacing the thread-safe queue with `collections.deque`.

## v0.6.0 (27 Apr. 2026)

### Changed

- Physically irreducible representations (`real=True`) are now defined on the little group of $\pm\mathbf{k}$ instead of only the little group of $\mathbf{k}$, following `docs/formulation/irreps/reality.md`. This fixes the output carrier for $2\mathbf{k} \not\equiv \mathbf{0}$ k-points. A new helper `get_little_group_of_pm_k` is available in `spgrep.symmetry.group`.

### Fixed

- Co-representation extension formula for `a_0 u` in all three Frobenius-Schur cases (`_enumerate_small_corepresentations_with_factor_system` in `spgrep.corep`): the right operand is now complex-conjugated as required by the co-representation multiplication law. The previous output violated the law whenever the source irrep of the unitary subgroup had non-real matrices. `enumerate_spinor_small_corepresentations` inherits the fix since it delegates to the same helper.

## v0.5.0 (19 Jan. 2026)

- The following modules are separated into subpackages: `spgrep.group`, `spgrep.representation`, `spgrep.pointgroup`, `spgrep.irreps`, `spgrep.tensor`, and `spgrep.transform`.
- Port `enumerate_point_subgroup` from spgrep-modulation
- Require `spglib>=2.7` as dependency

## v0.4.0 (15 Nov. 2025)

- Drop Python 3.9 support

## v0.3.11 (22 Jun. 2025)

- Further fix bug in physically irreducible representation

## v0.3.9 (21 Jun. 2025)

- Fix bug in physically irreducible representation

## v0.3.6 (18 Feb. 2025)

- Drop support for Python 3.8

## v0.3.5 (18 Jun. 2024)

- Make compatible with NumPy 2.0.0

## v0.3.3 (11 Jan. 2023)

- Improve comparison between linear subspaces [#53](https://github.com/spglib/spgrep/pull/53)
    - Use Grassmann distance to measure linear subspaces: [`spgrep.utils.grassmann_distance`][spgrep.utils.grassmann_distance]
    - Drop `spgrep.utils.contain_space`

## v0.3.2 (28 Dec. 2022)

- Clean documents and add JOSS draft [#50](https://github.com/spglib/spgrep/pull/50)

## v0.3.1 (15 Dec. 2022)

- Add co-representation [#47](https://github.com/spglib/spgrep/pull/47)
    - New functions to compute co-representations for spinor
        - [`spgrep.get_spacegroup_spinor_irreps`][spgrep.get_spacegroup_spinor_irreps]
        - [`spgrep.get_spacegroup_spinor_irreps_from_primitive_symmetry`][spgrep.get_spacegroup_spinor_irreps_from_primitive_symmetry]
        - [`spgrep.get_crystallographic_pointgroup_spinor_irreps_from_symmetry`][spgrep.get_crystallographic_pointgroup_spinor_irreps_from_symmetry]
    - Require a newer spglib as dependency: ``spglib>=2.0.2``

## v0.3.0 (17 Nov. 2022)

- Add spinor representation [#41](https://github.com/spglib/spgrep/pull/41)

## v0.2.12

- Generate symmetric tensor by Erdös method [`spgrep.tensors.get_symmetry_adapted_tensors`][spgrep.symmetry.tensor.get_symmetry_adapted_tensors] and [`spgrep.tensors.apply_intrinsic_symmetry`][spgrep.symmetry.tensor.apply_intrinsic_symmetry]
- Fix induced representation

## v0.2.11

- Add physically irreducible representation of space group
- Newly return Frobenius-Schur indicator from `enumerate_small_representations` and `enumerate_unitary_irreps`

## v0.2.9

- Add example notebooks

## v0.2.8

Initial release to PyPI

- Calculate irreducible representations (irreps) of space groups: [`spgrep.get_spacegroup_irreps`][spgrep.get_spacegroup_irreps] and [`spgrep.get_spacegroup_irreps_from_primitive_symmetry`][spgrep.get_spacegroup_irreps_from_primitive_symmetry]
- Calculate irreps of crystallographic point groups: [`spgrep.get_crystallographic_pointgroup_irreps_from_symmetry`][spgrep.get_crystallographic_pointgroup_irreps_from_symmetry]
- Calculate physically irreducible representations (irreps over real numbers)
- Apply projection operator: [`spgrep.representation.project_to_irrep`][spgrep.rep.irreps.project_to_irrep]
- Unique decomposition of crystallographic point group: [`spgrep.pointgroup.get_pointgroup_chain_generators`][spgrep.symmetry.pointgroup.get_pointgroup_chain_generators]
