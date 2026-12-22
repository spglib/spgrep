from __future__ import annotations

import numpy as np
import pytest
from moyopy import HallSymbolEntry

from spgrep._constants import ATOL
from spgrep.rep.irreps import is_unique_irreps, project_to_irrep
from spgrep.rep.representation import get_character, is_representation, is_unitary
from spgrep.spinor import enumerate_spinor_small_representations, get_spinor_factor_system
from spgrep.symmetry.enumerate import enumerate_small_representations, enumerate_unitary_irreps
from spgrep.symmetry.group import (
    check_cocycle_condition,
    get_cayley_table,
    get_factor_system_from_little_group,
    get_little_group,
)
from spgrep.symmetry.pointgroup import pg_dataset
from spgrep.symmetry.representation import (
    check_spacegroup_representation,
    get_regular_representation,
)
from spgrep.symmetry.transform import (
    get_primitive_transformation_matrix,
    transform_symmetry_and_kpoint,
    unique_primitive_symmetry,
)
from spgrep.utils import get_symmetry_from_hall_number


@pytest.mark.parametrize("method", [("Neto"), ("random")])
def test_get_irreps_random_C3v(method, C3v):
    irreps, _ = enumerate_unitary_irreps(C3v, method=method)

    # Check dimensions
    assert [irrep.shape[1] for irrep in irreps] == [1, 1, 2]
    # Check characters
    characters_expect = np.array(
        [
            [1, 1, 1, 1, 1, 1],  # A1
            [1, 1, 1, -1, -1, -1],  # A2
            [2, -1, -1, 0, 0, 0],  # E
        ]
    )
    characters_actual = np.array([get_character(irrep) for irrep in irreps])
    assert np.allclose(characters_actual, characters_expect)

    for irrep in irreps:
        assert is_unitary(irrep)


def test_tetragonal():
    # -42m
    rotations = np.array(
        [
            [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
            [[0, -1, 0], [-1, 0, 0], [1, 1, 1]],
            [[-1, -1, -1], [0, 0, 1], [0, 1, 0]],
            [[0, 0, -1], [1, 1, 1], [-1, 0, 0]],
            [[0, 0, 1], [1, 0, 0], [-1, -1, -1]],
            [[1, 1, 1], [0, -1, 0], [0, 0, -1]],
            [[-1, 0, 0], [0, 0, -1], [0, -1, 0]],
            [[0, 1, 0], [-1, -1, -1], [1, 0, 0]],
        ]
    )
    irreps, _ = enumerate_unitary_irreps(rotations, method="Neto")
    assert len(irreps) == 5


@pytest.mark.parametrize(
    "hall_number",
    [
        6,  # P2_1 (No. 4)
        350,  # P4_1 (No. 76)
        390,  # P-42_1m (No.113)
        431,  # P3_1 (No. 144)
        521,  # Pn-3m (No.224)
    ],
)
@pytest.mark.parametrize(
    "kpoint",
    [
        np.array([0.5, 0.5, 0]),
    ],
)
@pytest.mark.parametrize(
    "method",
    [
        "Neto",
        "random",
    ],
)
@pytest.mark.parametrize(
    "origin_shift",
    [
        np.array([1 / 3, 0, 0]),
        np.array([3 / 4, 0, 0]),
        np.array([3 / 4, 1 / 4, 0]),
    ],
)
def test_small_representation_with_origin_shift(hall_number, kpoint, method, origin_shift):
    rotations, translations = get_symmetry_from_hall_number(hall_number)
    little_rotations, little_translations, _ = get_little_group(rotations, translations, kpoint)
    assert len(little_rotations) > 0

    new_little_translations = []
    for R, tau in zip(little_rotations, little_translations):
        new_tau = np.remainder(tau + R @ origin_shift - origin_shift, 1)
        new_little_translations.append(new_tau)
    new_little_translations = np.array(new_little_translations)

    # Test factor system
    factor_system = get_factor_system_from_little_group(
        little_rotations, new_little_translations, kpoint
    )
    assert check_cocycle_condition(little_rotations, factor_system)

    # Test "weighted" irreps
    table = get_cayley_table(little_rotations)
    irreps, _ = enumerate_unitary_irreps(little_rotations, factor_system, method=method)
    assert sum(irrep.shape[1] ** 2 for irrep in irreps) == len(little_rotations)
    for irrep in irreps:
        assert is_representation(irrep, table, factor_system)

    # Test small representations
    small_reps, _ = enumerate_small_representations(
        little_rotations, new_little_translations, kpoint, method=method
    )
    assert sum(irrep.shape[1] ** 2 for irrep in small_reps) == len(little_rotations)
    for irrep in small_reps:
        assert check_spacegroup_representation(
            little_rotations, new_little_translations, kpoint, irrep
        )


@pytest.mark.parametrize("method", ["Neto", "random"])
@pytest.mark.parametrize("pg_symbol", list(pg_dataset))
def test_number_of_pointgroup_spinor_irreps(pg_symbol, method):
    for idx, setting in enumerate(pg_dataset[pg_symbol]):
        rotations = np.array(setting)
        irreps, factor_system, _ = enumerate_spinor_small_representations(
            _get_invariant_lattice(rotations), rotations, method=method
        )
        _assert_all_irreps(irreps, rotations, factor_system, f"{pg_symbol=}, {idx=}")


@pytest.fixture(scope="module")
def nonsymmorphic_groups():
    """Return primitive operations of one setting for each nonsymmorphic space-group type."""
    hall_numbers = {}
    for hall_number in range(1, 531):
        hall_numbers.setdefault(HallSymbolEntry(hall_number).number, hall_number)

    groups = {}
    for hall_number in hall_numbers.values():
        rotations, translations, _ = transform_symmetry_and_kpoint(
            get_primitive_transformation_matrix(hall_number),
            *get_symmetry_from_hall_number(hall_number),
            np.zeros(3),
        )
        rotations, translations, _ = unique_primitive_symmetry(rotations, translations)
        # The first setting of a symmorphic type has its origin at a site with full symmetry
        if not np.allclose(translations, 0):
            groups[hall_number] = (rotations, translations)

    assert len(groups) == 230 - 73  # 73 symmorphic types
    return groups


@pytest.mark.parametrize("method", ["Neto", "random"])
@pytest.mark.parametrize("spinor", [False, True])
@pytest.mark.parametrize(
    "kpoint",
    [
        [1 / 2, 0, 0],
        [0, 1 / 2, 0],
        [0, 0, 1 / 2],
        [0, 1 / 2, 1 / 2],
        [1 / 2, 0, 1 / 2],
        [1 / 2, 1 / 2, 0],
        [1 / 2, 1 / 2, 1 / 2],
        [1 / 4, 1 / 4, 1 / 4],  # P point for cI
        [1 / 3, 1 / 3, 1 / 2],  # H point for hP
        [1 / 4, 1 / 2, 3 / 4],  # W point for cF
    ],
)
def test_number_of_nonsymmorphic_small_representations(
    kpoint, spinor, method, nonsymmorphic_groups
):
    kpoint = np.array(kpoint)
    for hall_number, (rotations, translations) in nonsymmorphic_groups.items():
        little_rotations, little_translations, _ = get_little_group(
            rotations, translations, kpoint
        )
        factor_system = get_factor_system_from_little_group(
            little_rotations, little_translations, kpoint
        )
        if spinor:
            lattice = _get_invariant_lattice(rotations)
            factor_system = factor_system * get_spinor_factor_system(lattice, little_rotations)[0]
            irreps, _, _ = enumerate_spinor_small_representations(
                lattice, little_rotations, little_translations, kpoint, method=method
            )
        else:
            irreps, _ = enumerate_small_representations(
                little_rotations, little_translations, kpoint, method=method
            )
        _assert_all_irreps(irreps, little_rotations, factor_system, f"{hall_number=}")


def test_frobenius_schur_indicator(C4):
    _, indicators = enumerate_unitary_irreps(C4)
    assert sorted(indicators) == [0, 0, 1, 1]


def test_project_to_irrep(C3v):
    reg = get_regular_representation(C3v)
    irreps, _ = enumerate_unitary_irreps(C3v)

    count = 0
    for irrep in irreps:
        projected = project_to_irrep(reg, irrep)
        count += len(projected)

        for basis in projected:
            assert np.allclose(np.linalg.norm(basis, axis=1), 1)

    assert count == sum(irrep.shape[1] for irrep in irreps)


def _assert_all_irreps(irreps, rotations, factor_system, label):
    """Check that ``irreps`` has every projective irrep with ``factor_system`` exactly once."""
    count = _count_projective_irreps(get_cayley_table(rotations), factor_system)
    assert len(irreps) == count, label
    assert sum(irrep.shape[1] ** 2 for irrep in irreps) == len(rotations), label
    assert is_unique_irreps(irreps), label


def _count_projective_irreps(table, factor_system):
    r"""Count projective irreps without constructing them.

    The number of projective irreps with factor system $\omega$ is that of $\omega$-regular
    conjugacy classes, $\frac{1}{|G|} \sum_{gh=hg} \omega(g, h) / \omega(h, g)$.
    """
    commute = table == table.T
    count = np.sum((factor_system / factor_system.T)[commute]) / len(table)
    assert np.isclose(count, np.around(count.real), atol=ATOL)
    return int(np.around(count.real))


def _get_invariant_lattice(rotations):
    """Return row-wise basis vectors for which ``rotations`` are orthogonal."""
    metric = np.array([[1.0, 0.1, 0.2], [0.1, 1.3, 0.15], [0.2, 0.15, 1.7]])
    return np.linalg.cholesky(np.mean([r.T @ metric @ r for r in rotations], axis=0))
