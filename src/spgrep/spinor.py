"""Spin representation."""

from __future__ import annotations

from typing import Literal

import numpy as np

from spgrep._constants import ATOL, MAX_NUM_RANDOM_GENERATIONS, RTOL
from spgrep.symmetry.context import CrystalFrame
from spgrep.symmetry.enumerate import enumerate_unitary_irreps
from spgrep.symmetry.group import get_cayley_table, get_factor_system_from_little_group
from spgrep.utils import NDArray3D, NDArrayComplex, NDArrayFloat, NDArrayInt


def enumerate_spinor_small_representations(
    lattice: NDArrayFloat,
    little_rotations: NDArrayInt,
    little_translations: NDArrayFloat | None = None,
    kpoint: NDArrayFloat | None = None,
    method: Literal["Neto", "random"] = "Neto",
    rtol: float = RTOL,
    atol: float = ATOL,
    max_num_random_generations: int = MAX_NUM_RANDOM_GENERATIONS,
) -> tuple[list[NDArrayComplex], NDArrayComplex, NDArrayComplex]:
    r"""Enumerate all unitary irreps $\mathbf{D}^{\mathbf{k}\alpha}$ of little group for spinor.

    $$
    \begin{aligned}
    \mathbf{D}^{\mathbf{k}\alpha}(\mathbf{S}_{i}) \mathbf{D}^{\mathbf{k}\alpha}(\mathbf{S}_{j})
    = z(\mathbf{S}_{i}, \mathbf{S}_{j}) e^{ -i \mathbf{g}_{i} \cdot \mathbf{w}_{j} } \mathbf{D}^{\mathbf{k}\alpha}(\mathbf{S}_{k}),
    \end{aligned}
    $$

    where $\mathbf{g}_{i} = \mathbf{S}_{i}^{-1} \mathbf{k} - \mathbf{k}$.

    See [Spin representation][spin_representation] for Spgrep's convention of spinor-derived factor system.

    Parameters
    ----------
    lattice: array, (3, 3)
        Row-wise basis vectors. ``lattice[i, :]`` is the i-th lattice vector.
    little_rotations: array[int], (order, 3, 3)
    little_translations: array, (order, 3)
    kpoint: array, (3, )
    method: str, 'Neto' or 'random'
        'Neto': construct irreps from a fixed chain of subgroups of little co-group
        'random': construct irreps by numerically diagonalizing a random matrix commute with regular representation
    rtol: float
        Relative tolerance to distinguish difference eigenvalues
    atol: float
        Relative tolerance to compare
    max_num_random_generations: int
        Maximum number of trials to generate random matrix

    Returns
    -------
    irreps: list of unitary small representations (irreps of little group) with (order, dim, dim)
    spinor_factor_system: array, (order, order)
        ``spinor_factor_system[i, j]`` stands for factor system $z(\mathbf{S}_{i}, \mathbf{S}_{j})$
    unitary_rotations: array, (order, 2, 2)
        SU(2) rotations on spinor.
    """
    if little_translations is None:
        little_translations = np.zeros((len(little_rotations), 3))
    if kpoint is None:
        kpoint = np.zeros(3)

    # Factor system from spinor
    spinor_factor_system, unitary_rotations = get_spinor_factor_system(lattice, little_rotations)
    # Factor system from nonsymmorphic
    nonsymmorphic_factor_system = get_factor_system_from_little_group(
        little_rotations,
        little_translations,
        kpoint,
    )
    factor_system = spinor_factor_system * nonsymmorphic_factor_system

    # Compute irreps of little co-group
    little_cogroup_irreps, _ = enumerate_unitary_irreps(
        little_rotations,
        factor_system,
        real=False,  # Nonsense to consider real-value irreps
        method=method,
        rtol=rtol,
        atol=atol,
        max_num_random_generations=max_num_random_generations,
    )

    # Small representations of little group
    phases = np.array(
        [np.exp(-2j * np.pi * np.dot(kpoint, translation)) for translation in little_translations]
    )
    irreps = []
    for rep in little_cogroup_irreps:
        irreps.append(rep * phases[:, None, None])

    return irreps, spinor_factor_system, unitary_rotations


def get_spinor_factor_system(
    lattice: NDArrayFloat,
    rotations: NDArrayInt,
) -> tuple[NDArrayComplex, NDArrayComplex]:
    r"""Calculate spin-derived factor system of spin representation.

    $$
    \begin{aligned}
    \mathbf{U}(\mathbf{S}_{i}) \mathbf{U}(\mathbf{S}_{j})
    = z(\mathbf{S}_{i}, \mathbf{S}_{j}) \mathbf{U}(\mathbf{S}_{k})
    \end{aligned}
    $$

    where $\mathbf{S}_{i} \mathbf{S}_{j} = \mathbf{S}_{k}$.
    See [Spin representation][spin_representation] for Spgrep's convention of spinor-derived factor system $z(S_{i}, S_{j})$ and a map from orthogonal matrix $\mathbf{S}_{i} \in O(3)$ to unitary matrix $\mathbf{U}(\mathbf{S}_{i}) \in SU(2)$.

    Parameters
    ----------
    lattice: array, (3, 3)
        Row-wise basis vectors. ``lattice[i, :]`` is the i-th lattice vector.
    rotations: array, (order, 3, 3)
        Matrix group of $\{ \mathbf{S}_{i} \}_{i}$

    Returns
    -------
    spinor_factor_system: array, (order, order)
        ``factor_system[i, j]`` stands for $z(\mathbf{S}_{i}, \mathbf{S}_{j})$
    unitary_rotations: array, (order, 2, 2)
        ``unitary_rotations[i]`` stands for $\mathbf{U}(\mathbf{S}_{i}) \in SU(2)$.
        SU(2) rotations on spinor.
    """
    order = len(rotations)

    # Assign a SU(2) rotation for each O(3) operation
    unitary_rotations = np.zeros((order, 2, 2), dtype=np.complex128)
    cart_rotations: NDArray3D[np.float64] = CrystalFrame.from_lattice(
        lattice
    ).rotation_to_cartesian(rotations)
    for i, cart_rotation in enumerate(cart_rotations):
        unitary_rotations[i] = _spinor_rotation_from_cartesian(cart_rotation)

    # Factor system from spin
    table = get_cayley_table(rotations)
    products = unitary_rotations[:, None] @ unitary_rotations[None, :]
    product_rotations = unitary_rotations[table]
    negative_matches = np.all(np.isclose(products, -product_rotations), axis=(-2, -1))
    positive_matches = np.all(np.isclose(products, product_rotations), axis=(-2, -1))
    spinor_factor_system = np.select(
        [negative_matches, positive_matches], [-1, 1], default=0
    ).astype(np.complex128)

    return spinor_factor_system, unitary_rotations


def get_spinor_unitary_rotation(lattice: NDArrayFloat, rotation: NDArrayInt) -> NDArrayComplex:
    """Return unitary matrix for given orthogonal matrix."""
    cart_rotation = CrystalFrame.from_lattice(lattice).rotation_to_cartesian(rotation)
    return _spinor_rotation_from_cartesian(cart_rotation)


def _spinor_rotation_from_cartesian(cart_rotation: NDArrayFloat) -> NDArrayComplex:
    """Lift the proper part of a Cartesian orthogonal matrix to SU(2)."""
    proper_rotation = -cart_rotation if np.linalg.det(cart_rotation) < 0 else cart_rotation
    theta, cart_axis = get_rotation_angle_and_axis(proper_rotation)
    cos_half = np.cos(0.5 * theta)
    sin_half = np.sin(0.5 * theta)
    unitary_rotation = np.array(
        [
            [
                cos_half - 1j * cart_axis[2] * sin_half,
                sin_half * (-1j * cart_axis[0] - cart_axis[1]),
            ],
            [
                sin_half * (-1j * cart_axis[0] + cart_axis[1]),
                cos_half + 1j * cart_axis[2] * sin_half,
            ],
        ]
    )
    return unitary_rotation


def get_rotation_angle_and_axis(cart_rotation: NDArrayFloat) -> tuple[float, NDArrayFloat]:
    """Return angle and axis of a rotation.

    Angle is chosen between 0 and pi.
    """
    identity = np.eye(3)
    if np.allclose(cart_rotation, identity):
        # We choose theta=0 for identity operation as convention
        return 0.0, np.array([0, 0, 1])

    # Here, 0 < theta <= pi
    cos_theta = (np.trace(cart_rotation) - 1) / 2
    if np.isclose(cos_theta, -1):
        theta = np.pi
        eigvals, eigvecs = np.linalg.eig(cart_rotation)
        cart_axis = None
        for i in range(3):
            if not np.isclose(eigvals[i], 1):
                continue
            cart_axis = np.real(eigvecs[:, i])
            cart_axis /= np.linalg.norm(cart_axis)

            # Fix direction by lexicographic order
            for j in range(3):
                if not np.isclose(cart_axis[j], 0):
                    if cart_axis[j] < 0:
                        cart_axis *= -1
                    break
        assert cart_axis is not None  # A proper rotation has a unit eigenvalue.
    else:
        nondiag = np.array(
            [
                cart_rotation[1, 2] - cart_rotation[2, 1],
                cart_rotation[2, 0] - cart_rotation[0, 2],
                cart_rotation[0, 1] - cart_rotation[1, 0],
            ]
        )
        sin_theta = np.linalg.norm(nondiag) / 2
        # Since sin_theta >= 0, theta in (0, pi)
        theta = np.arctan2(sin_theta, cos_theta)

        cart_axis = nondiag / (-2 * sin_theta)

    return theta, cart_axis
