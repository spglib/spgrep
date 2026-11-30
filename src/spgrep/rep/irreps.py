from __future__ import annotations

from itertools import product
from warnings import warn

import numpy as np

from spgrep.utils import (
    NDArrayComplex,
    orthonormalize_with_pivoting,
)

from .representation import get_character


def project_to_irrep(
    representation: NDArrayComplex,
    irrep: NDArrayComplex,
    atol: float = 1e-6,  # A bit large tolerance setting to handle numerical noise in `representation`
    max_num_trials: int = 10,
) -> list[NDArrayComplex]:
    r"""Construct basis functions for ``irrep`` by linear combinations of basis functions of ``representation``.

    Parameters
    ----------
    representation: array, (order, dim, dim)
    irrep: array, (order, dim_irrep, dim_irrep)
        Unitary (projective) irrep with factor system s.t. $\mu(E, E) = 1$.
    atol: float, default=1e-6
        Absolute tolerance to check the multiplicity of ``irrep`` calculated from characters
    max_num_trials: int, default=10
        No longer used. The number of basis functions is determined by characters.

    Returns
    -------
    basis: list of array with (irrep_dim, dim)
        ``basis[n][i]`` is the ``i``-th partner of the ``n``-th set of basis functions:
        ``representation[k] @ basis[n][i] == sum(irrep[k, j, i] * basis[n][j] for j)``.
        If ``representation`` is unitary, all the basis vectors are orthonormal.
    """
    order = irrep.shape[0]
    dim_irrep = irrep.shape[1]
    dim = representation.shape[1]
    if representation.shape != (order, dim, dim) or irrep.shape != (order, dim_irrep, dim_irrep):
        raise ValueError("Given representation and irrep do not have consistent dimensions.")

    # Pre-compute number of independent basis vectors
    character_irrep = get_character(irrep)
    character = get_character(representation)
    # One for irrep over complex numbers. Two or four for physically irrep that is reducible over
    # complex numbers, which appears twice or four times in the inner product of characters.
    dim_commutant = np.around(np.sum(np.abs(character_irrep) ** 2) / order).astype(int)
    multiplicity = np.sum(np.conj(character_irrep) * character) / (order * dim_commutant)
    if not np.isclose(multiplicity, np.around(multiplicity), atol=atol):
        warn("Inner product of characters should return an integer.")
    num_basis = np.around(np.real(multiplicity)).astype(int)
    if num_basis == 0:
        return []

    # projections[i] = dim_irrep / order * sum_k conj(irrep[k, i, 0]) * representation[k]
    projections = (
        dim_irrep
        / order
        * np.einsum("ki,kmn->imn", np.conj(irrep[:, :, 0]), representation, optimize="greedy")
    )

    # projections[0] is idempotent and its rank is `num_basis * dim_commutant`. Each vector in its
    # image is the first partner of some set of basis functions. Choose them one by one with
    # pivoting instead of comparing each of them with tolerance.
    candidates = projections[0].T
    basis: list[NDArrayComplex] = []
    for _ in range(num_basis):
        norms = np.linalg.norm(candidates, axis=1)
        pivot = np.argmax(norms)
        if norms[pivot] <= atol:
            warn(
                "Inconsistent number of independent basis vectors "
                f"(expect={num_basis}, actual={len(basis)})."
            )
            break

        # The other partners are generated from the first one. They are orthonormal by
        # construction if `representation` is unitary.
        partners = projections @ (candidates[pivot] / norms[pivot])
        basis.append(partners)

        # Remove the first partners that the chosen basis functions already span
        spanned = orthonormalize_with_pivoting(
            partners @ projections[0].T, atol=atol, max_rank=dim_commutant
        )
        candidates = candidates - (candidates @ np.conj(spanned.T)) @ spanned

    return basis


def frobenius_schur_indicator(irrep: NDArrayComplex) -> int:
    r"""Inspect given unitary (projective) irrep is real, pseudo-real, or not unitary equivalent.

    $$
    \begin{aligned}
    \mathrm{indicator} =
    \frac{1}{|G|} \sum_{ g \in G } \chi(g^{2})
    \end{aligned}
    $$

    Parameters
    ----------
    irrep: array, (order, dim, dim)

    Returns
    -------
    indicator: int
        If ``indicator==1``, it is real Reps.
        If ``indicator==-1``, it is psedu-real Reps.
        Otherwise, it and adjoint Reps. are not equivalent.
    """
    order = irrep.shape[0]
    indicator = np.einsum("kij,kji->", irrep, irrep, optimize="greedy") / order
    indicator = int(np.around(np.real(indicator)))

    if indicator > 1:
        raise ValueError(f"Given representation is not irreducible: indicator={indicator}")

    return indicator


def is_equivalent_irrep(character1: NDArrayComplex, character2: NDArrayComplex) -> bool:
    """Return true if two irreps are equivalent."""
    order = character1.shape[0]
    return bool(np.around(np.sum(np.conj(character1) * character2)) == order)


def is_unique_irreps(irreps: list[NDArrayComplex]):
    characters = [get_character(irrep) for irrep in irreps]
    for (i, ci), (j, cj) in product(enumerate(characters), repeat=2):
        if is_equivalent_irrep(ci, cj) != (i == j):
            return False
    return True
