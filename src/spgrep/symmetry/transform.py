"""Transformation of space group and kpoints."""

from __future__ import annotations

from typing import Literal, TypeAlias, cast

import numpy as np
from moyopy import HallSymbolEntry

from spgrep.utils import NDArray3D, NDArrayFloat, NDArrayInt, ndarray2d_to_integer_tuple


def transform_symmetry_and_kpoint(
    transformation_matrix: NDArrayFloat,
    rotations: NDArrayInt,
    translations: NDArrayFloat,
    kpoint: NDArrayFloat,
) -> tuple[NDArrayInt, NDArrayFloat, NDArrayFloat]:
    r"""Return symmetry and k-vector coefficients in transformed coordinates.

    This function does not unique duplicated symmetry operations after applying transformation_matrix.

    Let a given transformation_matrix be $\mathbf{P}$.
    Symmetry operation $(\mathbf{R}, \mathbf{v})$ is transformed to
    $(\mathbf{P}, 0)^{-1} (\mathbf{R}, \mathbf{v}) (\mathbf{P}, 0) = (\mathbf{P}^{-1} \mathbf{R} \mathbf{P}, \mathbf{P}^{-1} \mathbf{v})$.
    Coefficients of k-vector $\mathbf{k}$ are transformed
    to $\mathbf{P}^{T} \mathbf{k}$.

    Parameters
    ----------
    transformation_matrix: array, (3, 3)
    rotations: array, (num_sym, 3, 3)
    translations: array, (num_sym, 3)
    kpoint: array, (3, )

    Returns
    -------
    transformed_rotations: array, (num_sym, 3, 3)
    transformed_translations: array, (num_sym, 3)
    transformed_kpoint: array, (3, )
    """
    # (R, t) -> (P^-1 R P, P^-1 t)
    pinv = np.linalg.inv(transformation_matrix)
    transformed_rotations = np.array(
        [pinv @ rotation @ transformation_matrix for rotation in rotations]
    )
    transformed_rotations = np.around(transformed_rotations).astype(int)
    # Never take modulus for translations here!
    transformed_translations = np.array([pinv @ translation for translation in translations])
    # k -> P^T k
    transformed_kpoint = transformation_matrix.T @ kpoint

    return transformed_rotations, transformed_translations, transformed_kpoint


def unique_primitive_symmetry(
    rotations: NDArray3D[np.int_],
    translations: NDArrayFloat,
    time_reversals: NDArrayInt | None = None,
) -> tuple[NDArrayInt, NDArrayFloat, list[int]]:
    """Remove duplicated symmetry operations.

    Parameters
    ----------
    rotations: array, (num_sym, 3, 3)
    translations: array, (num_sym, 3)
    time_reversals: (Optional) array, (num_sym, )
        If specified, operations with the same rotation and different time reversal are kept apart.

    Returns
    -------
    unique_rotations: array, (new_num_sym, 3, 3)
    unique_translations: array, (new_num_sym, 3)
    mapping_to_primitive_symmetry: array, (num_sym, )
        ``(rotations[i], translations[i])`` is transformed to
        ``(unique_rotations[j], unique_translations[j])``
        where ``j = mapping_to_primitive_symmetry[i]``.
    """
    if time_reversals is None:
        time_reversals = np.zeros(len(rotations), dtype=int)

    keys: list[tuple[tuple[tuple[int, ...], ...], int]] = []
    unique_rotations = []
    unique_translations = []
    mapping_to_primitive_symmetry = [-1 for _ in range(len(rotations))]
    for i, (rotation, translation) in enumerate(zip(rotations, translations)):
        key = (ndarray2d_to_integer_tuple(rotation), int(time_reversals[i]))
        try:
            # Duplicated symmetry operation
            j = keys.index(key)
        except ValueError:
            # New symmetry operation
            j = len(keys)
            keys.append(key)
            unique_rotations.append(rotation)
            unique_translations.append(np.remainder(translation, 1))
        mapping_to_primitive_symmetry[i] = j

    return np.array(unique_rotations), np.array(unique_translations), mapping_to_primitive_symmetry


def get_primitive_transformation_matrix(hall_number: int) -> NDArrayFloat:
    """Return transformation matrix from standard unit cell specified with hall_number
    into a primitive cell. The transformation matrix is consistent with Spglib's convention [1,2]
    and KVEC's convention [3].

    * [1] https://spglib.github.io/spglib/definition.html
    * [2] https://github.com/spglib/spglib/pull/137
    * [3] M. I. Aroyo, D. Orobengoa, G. de la Flor, E.S. Tasci, J. M. Perez-Mato
          and H. Wondratschek, Acta Cryst. A70 126-137 (2014).
    """
    centering = get_centering(HallSymbolEntry(hall_number).hall_symbol)
    if centering == "P":
        return np.eye(3)
    elif centering == "R":
        # Hexagonal axes. Rhombohedral axes have a Hall symbol with "P".
        return np.array(
            [
                [2 / 3, -1 / 3, -1 / 3],
                [1 / 3, 1 / 3, -2 / 3],
                [1 / 3, 1 / 3, 1 / 3],
            ]
        )
    elif centering == "A":
        return np.array(
            [
                [1, 0, 0],
                [0, 1 / 2, -1 / 2],
                [0, 1 / 2, 1 / 2],
            ]
        )
    elif centering == "B":
        return np.array(
            [
                [1 / 2, 0, -1 / 2],
                [0, 1, 0],
                [1 / 2, 0, 1 / 2],
            ]
        )
    elif centering == "C":
        return np.array(
            [
                [1 / 2, 1 / 2, 0],
                [-1 / 2, 1 / 2, 0],
                [0, 0, 1],
            ]
        )
    elif centering == "I":
        return np.array(
            [
                [-1 / 2, 1 / 2, 1 / 2],
                [1 / 2, -1 / 2, 1 / 2],
                [1 / 2, 1 / 2, -1 / 2],
            ]
        )
    elif centering == "F":
        return np.array(
            [
                [0, 1 / 2, 1 / 2],
                [1 / 2, 0, 1 / 2],
                [1 / 2, 1 / 2, 0],
            ]
        )

    raise ValueError("Unreachable!")


_CrystalSystem: TypeAlias = Literal[
    "triclinic", "monoclinic", "orthorhombic", "tetragonal", "trigonal", "hexagonal", "cubic"
]


def get_crystal_system(hall_number: int) -> _CrystalSystem:
    """Return crystal system from Hall number."""
    crystal_system_range: dict[_CrystalSystem, list[int]] = {
        "triclinic": [1, 2],
        "monoclinic": [3, 107],
        "orthorhombic": [108, 348],
        "tetragonal": [349, 429],
        "trigonal": [430, 461],
        "hexagonal": [462, 488],
        "cubic": [489, 530],
    }

    for csystem, (lb, ub) in crystal_system_range.items():
        if lb <= hall_number <= ub:
            return csystem

    raise ValueError(f"Unknown Hall number: {hall_number}")


_Centering: TypeAlias = Literal["P", "A", "B", "C", "I", "R", "F"]


def get_centering(hall_symbol: str) -> _Centering:
    """Return centering symbol from Hall symbol."""
    # The lattice symbol follows the optional inversion sign, e.g. "-P 2c 2b".
    return cast(_Centering, hall_symbol[1] if hall_symbol[0] == "-" else hall_symbol[0])
