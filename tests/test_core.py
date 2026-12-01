from __future__ import annotations

import numpy as np
import pytest

from spgrep.core import (
    get_crystallographic_pointgroup_irreps_from_symmetry,
    get_magnetic_spacegroup_coreps_from_primitive_symmetry,
    get_spacegroup_irreps,
    get_spacegroup_irreps_from_primitive_symmetry,
    get_spacegroup_spinor_irreps,
    get_spacegroup_spinor_irreps_from_primitive_symmetry,
)
from spgrep.rep.irreps import is_unique_irreps
from spgrep.rep.representation import is_representation, is_unitary
from spgrep.symmetry.group import (
    get_cayley_table,
)
from spgrep.symmetry.pointgroup import pg_dataset
from spgrep.symmetry.representation import check_spacegroup_representation
from spgrep.symmetry.transform import transform_symmetry_and_kpoint, unique_primitive_symmetry
from spgrep.utils import get_symmetry_from_hall_number


@pytest.mark.parametrize("method", [("Neto"), ("random")])
def test_get_crystallographic_pointgroup_irreps(method):
    for rotations in pg_dataset["4"]:
        irreps = get_crystallographic_pointgroup_irreps_from_symmetry(
            np.array(rotations), method=method
        )

        # Check exhaustiveness
        order = len(rotations)
        assert np.sum([irrep.shape[1] ** 2 for irrep in irreps]) == order

        # Check representation's property
        table = get_cayley_table(np.array(rotations))
        for irrep in irreps:
            assert is_representation(irrep, table)

        assert is_unique_irreps(irreps)


@pytest.mark.parametrize("method", [("Neto"), ("random")])
@pytest.mark.parametrize(
    "kpoint,shape_expect",
    [
        (np.array([0, 1 / 2, 0]), [2, 2]),  # X point
        (np.array([0, 0, 1 / 2]), [2, 2, 2, 2]),  # Z point
    ],
)
def test_get_spacegroup_irreps_from_primitive_symmetry_P42mnm(
    method, kpoint, shape_expect, P42mnm
):
    rotations, translations = P42mnm
    irreps, mapping_little_group = get_spacegroup_irreps_from_primitive_symmetry(
        rotations, translations, kpoint, method=method
    )
    assert [irrep.shape[1] for irrep in irreps] == shape_expect

    little_rotations = rotations[mapping_little_group]
    little_translations = translations[mapping_little_group]
    for irrep in irreps:
        assert check_spacegroup_representation(
            little_rotations, little_translations, kpoint, irrep
        )
        assert is_unitary(irrep)

    assert is_unique_irreps(irreps)


@pytest.mark.parametrize("method", [("Neto"), ("random")])
@pytest.mark.parametrize(
    "kpoint_conv,kpoint_prim_expect,shape_expect",
    [
        (np.array([0, 1, 0]), np.array([1 / 2, -1 / 2, 1 / 2]), [2, 2, 2, 6]),  # H point
        (np.array([1 / 2, 1 / 2, 0]), np.array([0, 0, 1 / 2]), [2, 2]),  # N point
    ],
)
def test_get_spacegroup_irreps_from_primitive_symmetry_Ia3d(
    method, kpoint_conv, kpoint_prim_expect, shape_expect, Ia3d
):
    rotations, translations = Ia3d

    # TODO: Refactor to function
    # Transform to primitive
    to_primitive = np.array(
        [
            [-1 / 2, 1 / 2, 1 / 2],
            [1 / 2, -1 / 2, 1 / 2],
            [1 / 2, 1 / 2, -1 / 2],
        ]
    )
    primitive_rotations, primitive_translations, primitive_kpoint = transform_symmetry_and_kpoint(
        to_primitive, rotations, translations, kpoint_conv
    )
    primitive_rotations, primitive_translations, _ = unique_primitive_symmetry(
        primitive_rotations, primitive_translations
    )
    assert primitive_rotations.shape == (48, 3, 3)
    assert primitive_translations.shape == (48, 3)
    assert np.allclose(primitive_kpoint, kpoint_prim_expect)

    primitive_irreps, mapping_little_group = get_spacegroup_irreps_from_primitive_symmetry(
        rotations=primitive_rotations,
        translations=primitive_translations,
        kpoint=primitive_kpoint,
        method=method,
    )
    assert np.sum([irrep.shape[1] ** 2 for irrep in primitive_irreps]) == len(mapping_little_group)
    assert sorted(irrep.shape[1] for irrep in primitive_irreps) == shape_expect

    little_primitive_rotations = primitive_rotations[mapping_little_group]
    little_primitive_translations = primitive_translations[mapping_little_group]
    for irrep in primitive_irreps:
        assert check_spacegroup_representation(
            little_primitive_rotations, little_primitive_translations, primitive_kpoint, irrep
        )
        assert is_unitary(irrep)

    assert is_unique_irreps(primitive_irreps)


@pytest.mark.parametrize("method", [("Neto"), ("random")])
@pytest.mark.parametrize(
    "kpoint,shape_expect,num_sym_expect",
    [
        (np.array([0, 1, 1 / 2]), [2, 2, 2], 36),  # T point for hR
        (np.array([-1 / 2, 1 / 2, 1 / 2]), [2], 12),  # L point for hR
    ],
)
def test_get_spacegroup_irreps(method, kpoint, shape_expect, num_sym_expect, corundum_cell):
    # Corundum structure, R-3c (No. 167)
    irreps, rotations, translations, mapping = get_spacegroup_irreps(
        *corundum_cell, kpoint=kpoint, method=method
    )
    assert [irrep.shape[1] for irrep in irreps] == shape_expect
    assert len(mapping) == num_sym_expect  # order of little co-group in conventional

    little_rotations = rotations[mapping]
    little_translations = translations[mapping]
    for irrep in irreps:
        assert check_spacegroup_representation(
            little_rotations, little_translations, kpoint, irrep
        )
        assert is_unitary(irrep)

    assert is_unique_irreps(irreps)


@pytest.mark.parametrize("solver", [get_spacegroup_irreps, get_spacegroup_spinor_irreps])
@pytest.mark.parametrize("custom_basis", [False, True])
def test_centering_phases_in_reciprocal_basis(corundum_cell, solver, custom_basis):
    lattice, _, _ = corundum_cell
    kpoint_conv = [1, 0.5, 0.25]
    if custom_basis:
        b1, b2, b3 = np.linalg.inv(lattice).T
        reciprocal_lattice = np.array([2 * b2, b3, b1 + b2])
        kpoint = [-0.25, 0.25, 1]
    else:
        reciprocal_lattice = None
        kpoint = kpoint_conv

    irreps, *_, rotations, translations, mapping = solver(
        *corundum_cell, kpoint=kpoint, reciprocal_lattice=reciprocal_lattice
    )
    # Each of the three R-centering translations acts by its Bloch phase.
    pure_translations = np.all(rotations[mapping] == np.eye(3), axis=(1, 2))
    assert np.count_nonzero(pure_translations) == 3
    phases = np.exp(-2j * np.pi * (translations[mapping][pure_translations] @ kpoint_conv))
    assert irreps
    for irrep in irreps:
        np.testing.assert_allclose(
            irrep[pure_translations], phases[:, None, None] * np.eye(irrep.shape[-1]), atol=1e-8
        )


def _structure_from_hall_number(hall_number):
    """Return a structure whose space group is the given Hall setting, in its conventional cell."""
    rotations, translations = get_symmetry_from_hall_number(hall_number)
    metric = np.array([[1.0, 0.1, 0.2], [0.1, 1.3, 0.15], [0.2, 0.15, 1.7]])
    lattice = 4 * np.linalg.cholesky(np.mean([r.T @ metric @ r for r in rotations], axis=0))
    positions = []
    numbers = []
    generic_points = [[0.1234, 0.2345, 0.3456], [0.4127, 0.0911, 0.2773], [0.3071, 0.3519, 0.0643]]
    for number, point in enumerate(generic_points):
        orbit = np.remainder(rotations @ np.array(point) + translations, 1)
        orbit = np.unique(np.remainder(np.around(orbit, 8), 1), axis=0)
        positions.extend(orbit)
        numbers.extend([number] * len(orbit))
    return lattice, np.array(positions), numbers


@pytest.mark.parametrize("method", [("Neto"), ("random")])
@pytest.mark.parametrize(
    "hall_number,kpoint",
    [
        # C2 in the A-centered setting b2 (Hall symbol A 2y), not the standard setting
        (10, np.array([0, 0, 1 / 2])),
        # C2/m in the A-centered setting b2 (Hall symbol -A 2y)
        (64, np.array([1 / 2, 0, 0])),
        # R3 with rhombohedral axes
        (434, np.array([0, 0, 0])),
        # Fm-3m in its conventional cell
        (523, np.array([1 / 2, 0, 0])),
    ],
)
def test_get_spacegroup_irreps_in_given_setting(method, hall_number, kpoint):
    lattice, positions, numbers = _structure_from_hall_number(hall_number)
    irreps, rotations, translations, mapping = get_spacegroup_irreps(
        lattice, positions, numbers, kpoint=kpoint, method=method
    )

    setting_rotations, _ = get_symmetry_from_hall_number(hall_number)
    assert len(rotations) == len(setting_rotations)

    # Operations that keep k up to a reciprocal lattice vector, which takes an integer value
    # on every lattice translation including the centering ones
    centerings = [t for r, t in zip(rotations, translations) if np.array_equal(r, np.eye(3))]
    stabilizer = []
    for i, rotation in enumerate(rotations):
        residual = rotation.T @ kpoint - kpoint
        values = [residual @ t for t in [*np.eye(3), *centerings]]
        if np.allclose(values, np.rint(values)):
            stabilizer.append(i)
    assert np.array_equal(mapping, stabilizer)

    little_cogroup_order = len({r.tobytes() for r in rotations[mapping]})
    assert sum(irrep.shape[1] ** 2 for irrep in irreps) == little_cogroup_order
    for irrep in irreps:
        assert check_spacegroup_representation(
            rotations[mapping], translations[mapping], kpoint, irrep
        )
        assert is_unitary(irrep)


@pytest.mark.parametrize("method", [("Neto"), ("random")])
def test_get_spacegroup_irreps_for_primitive_centered_cell(method):
    # Face-centered cubic structure given in a primitive cell
    lattice = 2 * np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0]])
    irreps, rotations, translations, mapping = get_spacegroup_irreps(
        lattice, np.zeros((1, 3)), [0], kpoint=np.zeros(3), method=method
    )

    assert len(rotations) == 48
    assert sorted(irrep.shape[1] for irrep in irreps) == [1, 1, 1, 1, 2, 2, 3, 3, 3, 3]
    for irrep in irreps:
        assert check_spacegroup_representation(
            rotations[mapping], translations[mapping], np.zeros(3), irrep
        )


@pytest.mark.parametrize("method", [("Neto"), ("random")])
def test_physically_irreps_of_already_real_irrep(method):
    # https://github.com/spglib/spgrep/issues/381
    # The intertwiner between an already real irrep and its conjugate has degenerate eigenvalues
    rotations, translations = get_symmetry_from_hall_number(229)  # Pnnn, origin choice 2
    kpoint = np.array([0, 0, 1 / 2])

    irreps, mapping_little_group = get_spacegroup_irreps_from_primitive_symmetry(
        rotations, translations, kpoint, real=True, method=method
    )

    assert [irrep.shape for irrep in irreps] == [(8, 2, 2), (8, 2, 2)]
    for irrep in irreps:
        assert np.isrealobj(irrep)
        assert is_unitary(irrep)
        assert check_spacegroup_representation(
            rotations[mapping_little_group], translations[mapping_little_group], kpoint, irrep
        )


@pytest.mark.parametrize("method", [("Neto"), ("random")])
@pytest.mark.parametrize(
    "hall_number,to_another_basis,kpoint_std",
    [
        # P312: spglib.get_pointgroup returned a singular transformation matrix for this basis
        (438, np.array([[1, -1, 0], [0, 1, 0], [0, 0, 1]]), np.array([1 / 2, 0, 0])),
        # P2: spglib.get_pointgroup returned a transformation matrix to a non-tabulated setting
        (3, np.array([[1, 0, 0], [0, 2, 1], [0, 3, 2]]), np.array([0, 0, 0])),
    ],
)
def test_irreps_in_another_primitive_basis(method, hall_number, to_another_basis, kpoint_std):
    # https://github.com/spglib/spgrep/issues/383
    rotations_std, translations_std = get_symmetry_from_hall_number(hall_number)
    rotations, translations, kpoint = transform_symmetry_and_kpoint(
        to_another_basis, rotations_std, translations_std, kpoint_std
    )

    irreps, mapping_little_group = get_spacegroup_irreps_from_primitive_symmetry(
        rotations, translations, kpoint, method=method
    )

    assert [irrep.shape for irrep in irreps] == [(2, 1, 1), (2, 1, 1)]
    assert is_unique_irreps(irreps)
    for irrep in irreps:
        assert is_unitary(irrep)
        assert check_spacegroup_representation(
            rotations[mapping_little_group], translations[mapping_little_group], kpoint, irrep
        )


@pytest.mark.parametrize("method", [("Neto"), ("random")])
def test_irreps_with_translations_shifted_by_lattice_vectors(method):
    # I4/mmm (No. 139) in a primitive cell, at a k-point where 2k is not a reciprocal lattice vector
    rotations, translations = get_symmetry_from_hall_number(424)
    to_primitive = np.array(
        [[-1 / 2, 1 / 2, 1 / 2], [1 / 2, -1 / 2, 1 / 2], [1 / 2, 1 / 2, -1 / 2]]
    )
    rotations, translations, kpoint = transform_symmetry_and_kpoint(
        to_primitive, rotations, translations, np.array([0, 0, 1 / 2])
    )
    rotations, translations, _ = unique_primitive_symmetry(rotations, translations)

    # Add a lattice vector to the translation of one of the two fourfold rotations, either of which
    # made the sum of characters of squared operations exceed the order of the little co-group
    fourfold_rotations = [
        i
        for i, rotation in enumerate(rotations)
        if np.trace(rotation) == 1 and np.isclose(np.linalg.det(rotation), 1)
    ]
    assert len(fourfold_rotations) == 2
    shifted_translations = translations.copy()
    shifted_translations[fourfold_rotations[0]] += np.array([0, 0, 1])

    irreps, mapping_little_group = get_spacegroup_irreps_from_primitive_symmetry(
        rotations, shifted_translations, kpoint, method=method
    )

    assert sorted(irrep.shape[1] for irrep in irreps) == [1, 1, 1, 1, 2]
    assert is_unique_irreps(irreps)
    for irrep in irreps:
        assert is_unitary(irrep)
        assert check_spacegroup_representation(
            rotations[mapping_little_group],
            shifted_translations[mapping_little_group],
            kpoint,
            irrep,
        )


@pytest.mark.parametrize(
    "solver,kwargs,message",
    [
        (get_spacegroup_irreps_from_primitive_symmetry, {}, "Specify symmetry operations"),
        (
            get_spacegroup_spinor_irreps_from_primitive_symmetry,
            {"lattice": np.eye(3)},
            "Specify symmetry operations",
        ),
        (
            get_magnetic_spacegroup_coreps_from_primitive_symmetry,
            {"time_reversals": np.zeros(2, dtype=int)},
            "Specify magnetic symmetry operations",
        ),
    ],
)
def test_primitive_solvers_reject_centering_translation(solver, kwargs, message):
    with pytest.raises(ValueError, match=message + " in primitive cell!"):
        solver(
            rotations=np.array([np.eye(3, dtype=int)] * 2),
            translations=np.array([[0, 0, 0], [0.5, 0.5, 0.5]]),
            kpoint=np.zeros(3),
            **kwargs,
        )


def test_kpoint_list_input_regression():
    # Regression for https://github.com/spglib/spgrep/issues/284
    # Passing kpoint as a Python list previously triggered list-concatenation
    # in `2 * kpoint` and produced doubled real irreps.
    rotations, translations = get_symmetry_from_hall_number(517)  # Pm-3m (No. 221)
    kpoint = [0.5, 0.5, 0.5]

    irreps_list, _ = get_spacegroup_irreps_from_primitive_symmetry(
        rotations, translations, kpoint, real=True
    )
    irreps_arr, _ = get_spacegroup_irreps_from_primitive_symmetry(
        rotations, translations, np.asarray(kpoint, dtype=float), real=True
    )
    assert [ir.shape for ir in irreps_list] == [ir.shape for ir in irreps_arr]
