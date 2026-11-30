from __future__ import annotations

import numpy as np
import pytest
from spglib import get_symmetry_from_database

from spgrep.rep.irreps import project_to_irrep
from spgrep.rep.representation import is_representation
from spgrep.symmetry.enumerate import enumerate_unitary_irreps
from spgrep.symmetry.group import get_cayley_table
from spgrep.symmetry.tensor import (
    apply_intrinsic_symmetry,
    get_invariant_symmetric_tensors,
    get_symmetry_adapted_tensors,
)


def get_standard_basis() -> list[np.ndarray]:
    # Basis for symmetric matrix in Voigt order (xx, yy, zz, yz, zx, xy)
    basis = [
        np.array(
            [
                [1, 0, 0],
                [0, 0, 0],
                [0, 0, 0],
            ],
            dtype=np.float64,
        ),
        np.array(
            [
                [0, 0, 0],
                [0, 1, 0],
                [0, 0, 0],
            ],
            dtype=np.float64,
        ),
        np.array(
            [
                [0, 0, 0],
                [0, 0, 0],
                [0, 0, 1],
            ],
            dtype=np.float64,
        ),
        np.array(
            [
                [0, 0, 0],
                [0, 0, 1],
                [0, 1, 0],
            ],
            dtype=np.float64,
        )
        / np.sqrt(2),
        np.array(
            [
                [0, 0, 1],
                [0, 0, 0],
                [1, 0, 0],
            ],
            dtype=np.float64,
        )
        / np.sqrt(2),
        np.array(
            [
                [0, 1, 0],
                [1, 0, 0],
                [0, 0, 0],
            ],
            dtype=np.float64,
        )
        / np.sqrt(2),
    ]
    return basis


def get_representation_on_symmetric_matrix(rotations: np.ndarray) -> np.ndarray:
    # take [e_{1,1}, e_{2,2}, e_{3,3}, e_{2,3}, e_{3,1}, e_{1,2}] as basis
    basis = get_standard_basis()
    rep = np.zeros((len(rotations), len(basis), len(basis)))
    for pos, rotation in enumerate(rotations):
        for j, bj in enumerate(basis):
            # operated = rotation.T @ bj @ rotation
            operated = rotation @ bj @ rotation.T
            for i, bi in enumerate(basis):
                rep[pos, i, j] = np.sum(operated * bi) / np.sum(bi * bi)

    # Sanity check if `rep` satisfy property of representation
    table = get_cayley_table(rotations)
    assert is_representation(rep, table)

    return rep


@pytest.mark.parametrize(
    "hall_number,rank,num_expect",
    [
        # Pm-3m (No. 221)
        (517, 1, 1),
        (517, 2, 3),
        (517, 3, 6),
        (517, 4, 11),
        # P6/mmm (No. 191)
        (485, 1, 2),
        (485, 2, 5),
        (485, 3, 10),
        (485, 4, 19),
        # P3 (No. 143): non-orthogonal representation and physically irreps of complex type
        (430, 2, 7),
        (430, 3, 20),
        # P23 (No. 195): physically irreps of complex type
        (489, 4, 14),
    ],
)
def test_symmetric_tensor(hall_number, rank, num_expect):
    symmetry = get_symmetry_from_database(hall_number=hall_number)
    rotations = symmetry["rotations"]

    rep = get_representation_on_symmetric_matrix(rotations)
    tensors = get_symmetry_adapted_tensors(rep, rotations, rank, real=True)
    sym_tensors = apply_intrinsic_symmetry(tensors)

    assert len(sym_tensors) == num_expect

    for tensor in sym_tensors:
        assert is_invariant_tensor(rep, tensor)


@pytest.mark.parametrize(
    "hall_number,rank,num_expect",
    [
        # Pm-3m (No. 221)
        (517, 2, 3),
        (517, 4, 11),
        (517, 6, 32),
        # P6/mmm (No. 191)
        (485, 4, 19),
        (485, 6, 57),
        # P3 (No. 143)
        (430, 3, 20),
        (430, 5, 84),
    ],
)
def test_invariant_symmetric_tensors(hall_number, rank, num_expect):
    symmetry = get_symmetry_from_database(hall_number=hall_number)
    rotations = symmetry["rotations"]

    rep = get_representation_on_symmetric_matrix(rotations)
    tensors = get_invariant_symmetric_tensors(rep, rank)

    assert len(tensors) == num_expect
    for tensor in tensors:
        assert is_invariant_tensor(rep, tensor)
        for axis in range(1, rank):
            assert np.allclose(tensor, np.swapaxes(tensor, 0, axis))

    flatten = np.array([tensor.reshape(-1) for tensor in tensors])
    assert np.allclose(flatten @ flatten.T, np.eye(num_expect))

    # Should span the same space as symmetrized symmetry-adapted tensors
    if rank <= 4:
        expects = apply_intrinsic_symmetry(
            get_symmetry_adapted_tensors(rep, rotations, rank, real=True)
        )
        flatten_expects = np.array([tensor.reshape(-1) for tensor in expects])
        assert np.allclose(flatten_expects @ flatten.T @ flatten, flatten_expects)


def test_project_to_irrep_nonunitary():
    # P3 (No. 143): `rep` is not unitary and two-dimensional physically irrep is reducible over
    # complex numbers
    rotations = get_symmetry_from_database(hall_number=430)["rotations"]
    rep = get_representation_on_symmetric_matrix(rotations)
    irreps, _ = enumerate_unitary_irreps(rotations, real=True)

    count = 0
    for irrep in irreps:
        for basis in project_to_irrep(rep, irrep):
            count += basis.shape[0]
            # rep[k] @ basis[i] = sum_j irrep[k, j, i] * basis[j]
            assert np.allclose(
                np.einsum("kmn,in->kim", rep, basis),
                np.einsum("kji,jm->kim", irrep, basis),
            )
    assert count == rep.shape[1]


def is_invariant_tensor(rep: np.ndarray, tensor: np.ndarray) -> bool:
    for matrix in rep:
        rotated = tensor
        for axis in range(tensor.ndim):
            rotated = np.moveaxis(np.tensordot(matrix, rotated, axes=(1, axis)), 0, axis)
        if not np.allclose(rotated, tensor):
            return False
    return True
