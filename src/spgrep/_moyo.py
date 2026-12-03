"""Symmetry search of crystal structures with moyopy."""

from __future__ import annotations

import numpy as np
from moyopy import (
    Cell,
    CollinearMagneticCell,
    MoyoCollinearMagneticDataset,
    MoyoDataset,
    MoyoNonCollinearMagneticDataset,
    NonCollinearMagneticCell,
)
from numpy.typing import ArrayLike

from spgrep.utils import NDArrayFloat, NDArrayInt


def search_symmetry(
    lattice: ArrayLike,
    positions: ArrayLike,
    numbers: ArrayLike,
    magmoms: NDArrayFloat | None = None,
    symprec: float = 1e-5,
) -> tuple[NDArrayInt, NDArrayFloat, NDArrayInt | None, NDArrayFloat]:
    """Search symmetry operations of given structure.

    Parameters
    ----------
    lattice: array, (3, 3)
        Row-wise basis vectors. ``lattice[i, :]`` is the i-th lattice vector.
    positions: array, (num_atoms, 3)
        Fractional coordinates of sites
    numbers: array, (num_atoms, )
        Integer list specifying atomic species
    magmoms: (Optional) array, (num_atoms, ) or (num_atoms, 3)
        Collinear or non-collinear magnetic moments.
        If specified, magnetic symmetry operations are searched.
    symprec: float
        Tolerance in Cartesian distance for searching symmetry operations

    Returns
    -------
    rotations: array[int], (num_sym, 3, 3)
    translations: array, (num_sym, 3)
    time_reversals: array[int] | None, (num_sym, )
        None if ``magmoms`` is not specified.
    to_primitive: array, (3, 3)
        Transformation matrix from the given cell to a primitive cell.
        For a magnetic structure, the lattice of the primitive cell consists of
        the translations without time reversal.
    """
    # The operations and ``to_primitive`` refer to the given cell, so the Cartesian orientation
    # of moyopy's standardized cells is not needed (``rotate_basis=False``).
    basis = np.asarray(lattice, dtype=float).tolist()
    positions = np.asarray(positions, dtype=float).tolist()
    numbers = np.asarray(numbers, dtype=int).tolist()

    if magmoms is None:
        dataset = MoyoDataset(Cell(basis, positions, numbers), symprec=symprec, rotate_basis=False)
        return (
            np.array(dataset.operations.rotations, dtype=int),
            np.array(dataset.operations.translations, dtype=float),
            None,
            np.array(dataset.prim_std_linear, dtype=float),
        )

    magmoms = np.asarray(magmoms, dtype=float)
    magnetic_dataset: MoyoCollinearMagneticDataset | MoyoNonCollinearMagneticDataset
    if magmoms.ndim == 1:
        magnetic_dataset = MoyoCollinearMagneticDataset(
            CollinearMagneticCell(basis, positions, numbers, magmoms.tolist()),
            symprec=symprec,
            rotate_basis=False,
        )
    else:
        magnetic_dataset = MoyoNonCollinearMagneticDataset(
            NonCollinearMagneticCell(basis, positions, numbers, magmoms.tolist()),
            symprec=symprec,
            rotate_basis=False,
        )
    operations = magnetic_dataset.magnetic_operations
    return (
        np.array(operations.rotations, dtype=int),
        np.array(operations.translations, dtype=float),
        np.array(operations.time_reversals, dtype=int),
        np.array(magnetic_dataset.prim_std_linear, dtype=float),
    )
