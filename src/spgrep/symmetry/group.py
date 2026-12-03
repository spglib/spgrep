"""Group-theory related functions for crystal."""

from __future__ import annotations

from itertools import product

import numpy as np

from spgrep._constants import ATOL
from spgrep.utils import (
    NDArray3D,
    NDArrayBool,
    NDArrayComplex,
    NDArrayFloat,
    NDArrayInt,
    ndarray2d_to_integer_tuple,
)


def get_cayley_table(
    rotations: NDArrayInt, time_reversals: NDArrayInt | None = None
) -> NDArrayInt:
    """Calculate Group multiplication table.

    Parameters
    ----------
    rotations: array[int], (order, 3, 3)
    time_reversals: (Optional) array[int], (order, )

    Returns
    -------
    table: (order, order)
        ``table[i, j] = k`` if ``rotations[i] @ rotations[j] == rotations[k]``
    """
    order = rotations.shape[0]
    if time_reversals is None:
        time_reversals = np.zeros((order,), dtype=np.int_)

    rotations_int = np.around(rotations).astype(int).reshape(order, 9).tolist()
    operation_indices: dict[tuple[tuple[int, ...], int], int] = {}
    for i, (rotation, time_reversal) in enumerate(zip(rotations_int, time_reversals.tolist())):
        operation_indices.setdefault((tuple(rotation), time_reversal), i)

    products = rotations[:, None] @ rotations[None, :]
    products_int = np.around(products).astype(int).reshape(order * order, 9).tolist()
    product_time_reversals = np.not_equal.outer(time_reversals, time_reversals).ravel()
    try:
        table = np.fromiter(
            (
                operation_indices[(tuple(rotation), time_reversal)]
                for rotation, time_reversal in zip(products_int, product_time_reversals)
            ),
            dtype=int,
            count=order * order,
        )
    except KeyError as exc:
        raise ValueError("Should specify a matrix group.") from exc

    return table.reshape(order, order)


def is_matrix_group(rotations: NDArrayInt) -> bool:
    """Return True iff given integer matrices forms group."""
    try:
        table = get_cayley_table(rotations)
    except ValueError:
        return False

    # Check if each element appears only once in a row
    order = rotations.shape[0]
    for i in range(order):
        if set(table[i]) != set(range(order)):
            return False

    return True


def _time_reversal_signs(time_reversals: NDArrayInt | None, order: int) -> NDArrayInt:
    """Return -1 for anti-unitary and +1 for unitary operations."""
    if time_reversals is None:
        return np.ones(order, dtype=int)
    return 1 - 2 * np.asarray(time_reversals, dtype=int)


def get_factor_system_from_little_group(
    little_rotations: NDArrayInt,
    little_translations: NDArrayFloat,
    kpoint: NDArrayFloat,
    little_time_reversals: NDArrayInt | None = None,
) -> NDArrayComplex:
    r"""Calculate factor system of projective representation of little co-group.

    $$
    \begin{aligned}
    D^{\mathbf{k}}_{p}(S_{i}) D^{\mathbf{k}}_{p}(S_{j})
    = \exp \left( -i \mathbf{g}_{i} \cdot \mathbf{w}_{j} \right) D^{\mathbf{k}}_{p}(S_{k})
    \end{aligned}
    $$

    where $S_{i}S_{j} = S_{k}$ and $\mathbf{g}_{i} = S_{i}^{\top} \mathbf{k} - \mathbf{k}$.
    For an anti-unitary operation $S_{i}\theta$, the Bloch phase of the right operand is
    complex conjugated and $\mathbf{g}_{i} = S_{i}^{\top} \mathbf{k} + \mathbf{k}$.

    Parameters
    ----------
    little_rotations: array, (order, 3, 3)
        Linear parts of coset of little group stabilizing ``kpoint``.
    little_translations: array, (order, 3)
        Translation parts of coset of little group stabilizing ``kpoint``.
    kpoint: array, (3, )
    little_time_reversals: array[int] | None, (order, )
        If ``little_time_reversals[i] == 1``, the ``i``-th operation is anti-unitary.
        If None, all operations are treated as unitary.

    Returns
    -------
    factor_system: array, (order, order)
        Factor system of representations of little co-group that have one-to-one correspondence to small representations
    """
    # Never take modulus!
    signs = _time_reversal_signs(little_time_reversals, len(little_rotations))
    residuals = (little_rotations.transpose(0, 2, 1) @ kpoint - signs[:, None] * kpoint).astype(
        np.float64
    )
    return np.exp(-2j * np.pi * (residuals @ little_translations.T)).astype(np.complex128)


def get_little_group(
    rotations: NDArrayInt,
    translations: NDArrayFloat,
    kpoint: NDArrayFloat,
    atol: float = ATOL,
    time_reversals: NDArrayInt | None = None,
) -> tuple[NDArrayInt, NDArrayFloat, NDArrayInt]:
    r"""Return coset of little group of given space group which stabilize kpoint under rotations.

    In fractional reciprocal coordinates, an anti-unitary operation $S\theta$ maps
    $\mathbf{k}$ to $-S^{-\top}\mathbf{k}$, so it belongs to the little group when
    $S^{\top}\mathbf{k} \equiv -\mathbf{k}$.

    Parameters
    ----------
    rotations: array, (order, 3, 3)
    translations: array, (order, 3)
    kpoint: array, (3, )
    time_reversals: array[int] | None, (order, )
        If ``time_reversals[i] == 1``, the ``i``-th operation is anti-unitary.
        If None, all operations are treated as unitary.

    Returns
    -------
    little_rotations: array, (little_group_order, 3, 3)
    little_translations: array, (little_group_order, 3)
    mapping_little_group: array, (little_group_order, )
        Let ``i = mapping_little_group[idx]``.
        ``(rotations[i], translations[i])`` belongs to the little group of given space space group and kpoint.
    """
    little_rotations = []
    little_translations = []
    mapping_little_group = []

    signs = _time_reversal_signs(time_reversals, len(rotations))
    for i, (rotation, translation, sign) in enumerate(zip(rotations, translations, signs)):
        residual = rotation.T @ kpoint - sign * kpoint
        residual = residual - np.rint(residual)
        if not np.allclose(residual, 0, atol=atol):
            continue
        little_rotations.append(rotation)
        little_translations.append(translation)
        mapping_little_group.append(i)

    return (
        np.array(little_rotations),
        np.array(little_translations),
        np.array(mapping_little_group),
    )


def get_little_group_of_pm_k(
    rotations: NDArrayInt,
    translations: NDArrayFloat,
    kpoint: NDArrayFloat,
    atol: float = ATOL,
) -> tuple[NDArrayInt, NDArrayFloat, NDArrayInt, NDArrayBool]:
    r"""Return coset of little group of $\pm \mathbf{k}$.

    Returns operations that stabilize $\{\mathbf{k}, -\mathbf{k}\}$ as a
    set (i.e. $\mathbf{S}^{\top}\mathbf{k} \equiv \pm \mathbf{k}$ mod
    reciprocal lattice). See [Little group $\mathcal{G}^{\mathbf{k}\bar{\mathbf{k}}}$ of $\pm\mathbf{k}$][pir_kbark].

    Parameters
    ----------
    rotations: array, (order, 3, 3)
    translations: array, (order, 3)
    kpoint: array, (3, )

    Returns
    -------
    little_rotations: array, (little_group_order, 3, 3)
    little_translations: array, (little_group_order, 3)
    mapping_little_group: array, (little_group_order, )
        ``(rotations[mapping_little_group[idx]], translations[mapping_little_group[idx]])``
        belongs to the little group of $\pm \mathbf{k}$.
    flip_k: array[bool], (little_group_order, )
        ``flip_k[idx]`` is ``False`` iff the ``idx``-th operation stabilizes
        $\mathbf{k}$ itself, and ``True`` iff it maps
        $\mathbf{k} \to -\mathbf{k}$ (but not $\mathbf{k}$).
        When $2\mathbf{k} \equiv \mathbf{0}$ every stabilizing operation
        counts as ``False``, so ``flip_k`` is all ``False`` and the output
        agrees with [`get_little_group`][spgrep.symmetry.group.get_little_group].
    """
    little_rotations = []
    little_translations = []
    mapping_little_group = []
    flip_k = []

    for i, (rotation, translation) in enumerate(zip(rotations, translations)):
        residual_plus = rotation.T @ kpoint - kpoint
        residual_plus = residual_plus - np.rint(residual_plus)
        stabilizes = np.allclose(residual_plus, 0, atol=atol)

        residual_minus = rotation.T @ kpoint + kpoint
        residual_minus = residual_minus - np.rint(residual_minus)
        flips = np.allclose(residual_minus, 0, atol=atol)

        if not (stabilizes or flips):
            continue

        little_rotations.append(rotation)
        little_translations.append(translation)
        mapping_little_group.append(i)
        # If both hold (i.e. 2k equiv 0), treat as unitary (False).
        flip_k.append(not stabilizes)

    return (
        np.array(little_rotations),
        np.array(little_translations),
        np.array(mapping_little_group),
        np.array(flip_k, dtype=np.bool_),
    )


def check_cocycle_condition(
    rotations: NDArray3D[np.int_],
    factor_system: NDArrayComplex,
) -> bool:
    """Return true if given factor system satisfies the cocycle condition."""
    if not is_matrix_group(rotations):
        return False

    rotations_int = [ndarray2d_to_integer_tuple(r) for r in rotations]

    for i, j, k in product(range(len(rotations)), repeat=3):
        jk = rotations_int.index(ndarray2d_to_integer_tuple(rotations[j] @ rotations[k]))
        ij = rotations_int.index(ndarray2d_to_integer_tuple(rotations[i] @ rotations[j]))
        if not np.isclose(
            factor_system[i, jk] * factor_system[j, k], factor_system[ij, k] * factor_system[i, j]
        ):
            return False

    return True


def decompose_by_maximal_space_subgroup(
    rotations: NDArrayInt,
    translations: NDArrayFloat,
    time_reversals: NDArrayInt,
) -> tuple[list[int], list[int], int] | None:
    r"""Coset-decompose magnetic space group $M$ by its maximal space subgroup (XSG) $D(M)$.

    If given magnetic space group is type I, return None.

    $$
    \begin{aligned}
    M = D(M) \sqcup D(M) a_{0}
    \end{aligned}
    $$

    Returns
    -------
    xsg_indices: list[int]
        List of indices for XSG
    time_reversal_indices: list[int]
        Let ``xsg_indices[i]`` = $(\mathbf{W}_{i}, \mathbf{w}_{i})$.
        Then, ``time_reversal_indices[i]`` $\equiv (\mathbf{W}_{i}, \mathbf{w}_{i}) a_{0}$.
    a0_idx: int
        Index of $a_{0}$ in given list of symmetries
    """
    if np.all(time_reversals == 1):
        # Type-I MSG
        return None

    # Search for coset representative
    conjugator_rotation = None
    conjugator_translation = None
    a0_idx = -1
    for i, (rot, trans, tr) in enumerate(zip(rotations, translations, time_reversals)):
        if tr == 0:
            continue
        conjugator_rotation = rot.copy()
        conjugator_translation = trans.copy()
        a0_idx = i
        break

    # Map XSG to time-reversal operations
    order = len(rotations)
    xsg_indices: list[int] = list(np.arange(order)[time_reversals == 0])
    time_reversal_indices = []
    for i in xsg_indices:
        rot = rotations[i]
        trans = translations[i]
        # (W, w) (R0, v0) = (W @ R0, W @ v0 + w)
        new_rot = rot @ conjugator_rotation
        new_trans = rot @ conjugator_translation + trans
        for j in range(order):
            if time_reversals[j] == 0:
                continue
            if not np.allclose(new_rot, rotations[j]):
                continue
            diff = np.remainder(new_trans - translations[j], 1)
            diff -= np.rint(diff)
            if np.allclose(diff, 0):
                time_reversal_indices.append(j)
                break

    return xsg_indices, time_reversal_indices, a0_idx
