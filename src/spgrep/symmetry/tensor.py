"""Symmetric tensor."""

from __future__ import annotations

from itertools import combinations_with_replacement, permutations, product
from warnings import warn

import numpy as np

from spgrep._constants import ATOL
from spgrep.rep.irreps import is_equivalent_irrep, project_to_irrep
from spgrep.rep.representation import get_character, get_direct_product
from spgrep.utils import (
    NDArrayComplex,
    NDArrayFloat,
    NDArrayInt,
    orthonormalize_with_pivoting,
)

from .enumerate import enumerate_unitary_irreps


def get_symmetry_adapted_tensors(
    rep: NDArrayComplex | NDArrayFloat,
    rotations: NDArrayInt,
    rank: int,
    real: bool = False,
    atol: float = ATOL,
) -> list[NDArrayComplex] | list[NDArrayFloat]:
    """Calculate symmetry-adapted tensors with rank=``rank``.

    Parameters
    ----------
    rep: array, (order, dim, dim)
        Representation matrices
    rotations: array, (order, 3, 3)
    rank: int
        Rank of returned tensor
    real: bool

    Returns
    -------
    tensors: list of symmetry-adapted ``rank``-tensor with (dim, ..., dim)
    """
    order = rep.shape[0]

    irreps, _ = enumerate_unitary_irreps(rotations, real=real, atol=atol)
    all_vector_basis = []
    for irrep in irreps:
        list_basis = project_to_irrep(rep, irrep, atol=atol)
        for basis in list_basis:
            all_vector_basis.append((basis, irrep))

    # Iteratively construct irreps for rank-`tensor` including not invariant ones
    all_tensor_basis = all_vector_basis[:]
    for _ in range(rank - 1):
        next_all_tensor_basis = []
        for (tensor_basis, tensor_irrep), (vector_basis, vector_irrep) in product(
            all_tensor_basis, all_vector_basis
        ):
            # tensor_basis: (dim_tensor, dim(1), ..., dim(p-1))
            # vector_basis: (dim_vector, dim)
            dim_tensor = tensor_irrep.shape[1]
            dim_vector = vector_irrep.shape[1]
            direct_rep = get_direct_product(tensor_irrep, vector_irrep)
            for irrep in irreps:
                dim_irrep = irrep.shape[1]
                decomposed = project_to_irrep(direct_rep, irrep, atol=atol)
                for coeff in decomposed:
                    coeff = coeff.reshape(dim_irrep, dim_tensor, dim_vector)
                    # new_basis: (dim_irrep, dim(1), ..., dim(p))
                    new_basis = np.einsum(
                        "ijk,j...,ka->i...a", coeff, tensor_basis, vector_basis, optimize="greedy"
                    )
                    next_all_tensor_basis.append((new_basis, irrep))

        all_tensor_basis = next_all_tensor_basis

    # Take invariant tensors
    identity_character = np.ones((order,))
    tensors = []
    for basis, irrep in all_tensor_basis:
        if irrep.shape[1] > 1:
            continue
        character = get_character(irrep)
        if is_equivalent_irrep(character, identity_character):
            tensors.append(basis[0, ...])

    return tensors


def apply_intrinsic_symmetry(
    tensors: list[NDArrayComplex] | list[NDArrayFloat],
    atol: float = 1e-6,  # A bit large tolerance setting to handle numerical noise
) -> list[NDArrayComplex] | list[NDArrayFloat]:
    """Apply symmetric group on tensors.

    Parameters
    ----------
    tensors: list of tensors with the same shape (dim, ..., dim)
    atol: float
        Symmetrized tensors are regarded as linearly dependent if the norm of their independent
        component is not larger than ``atol``, where ``tensors`` are normalized in advance.

    Returns
    -------
    sym_tensors: list of orthonormal tensors that span the symmetrized ``tensors``
    """
    if len(tensors) == 0:
        return []

    shape = tensors[0].shape
    perms = list(permutations(range(len(shape))))
    symmetrized = np.array(
        [
            sum(np.transpose(coeff, axes=perm) for perm in perms).reshape(-1)
            / (len(perms) * np.linalg.norm(coeff))
            for coeff in tensors
        ]
    )
    sym_tensors = [
        basis.reshape(shape) for basis in orthonormalize_with_pivoting(symmetrized, atol=atol)
    ]

    return sym_tensors


def get_invariant_symmetric_tensors(
    rep: NDArrayComplex | NDArrayFloat,
    rank: int,
    atol: float = 1e-6,  # A bit large tolerance setting to handle numerical noise in ``rep``
) -> list[NDArrayComplex] | list[NDArrayFloat]:
    """Calculate invariant tensors with rank=``rank`` that are symmetric for all indices.

    This function returns a basis of the same space as ``get_symmetry_adapted_tensors`` followed
    by ``apply_intrinsic_symmetry``. It acts only on symmetric tensors, whose number of
    independent components grows polynomially with ``rank``, and never decomposes Kronecker
    products. Thus, it is suited to higher ranks.

    A symmetric tensor is identified with a homogeneous polynomial of degree ``rank`` in ``dim``
    variables, on which ``rep[k]`` acts by substituting variables. The invariant tensors are
    the image of the average of these actions over the group, and its trace gives their number.

    Parameters
    ----------
    rep: array, (order, dim, dim)
        Representation matrices
    rank: int
        Rank of returned tensor
    atol: float
        Absolute tolerance to check the number of invariant tensors

    Returns
    -------
    tensors: list of invariant symmetric ``rank``-tensor with (dim, ..., dim)
        ``np.einsum("ia,jb,ab->ij", rep[k], rep[k], tensors[n])`` is equal to ``tensors[n]`` for
        ``rank=2``. The tensors are orthonormal.
    """
    order, dim = rep.shape[0], rep.shape[1]

    # monomials[k][i] is the ascending indices of variables in the i-th monomial of degree k
    monomials = [
        np.array(list(combinations_with_replacement(range(dim), degree)), dtype=int)
        for degree in range(rank + 1)
    ]

    # raised[k][a, i]: monomial of degree k+1 obtained by multiplying the a-th variable to
    # the i-th monomial of degree k
    raised = []
    # parents[k][j], lasts[k][j]: the j-th monomial of degree k+1 is the product of
    # the parents[k][j]-th monomial of degree k and the lasts[k][j]-th variable
    parents = []
    lasts = []
    for degree in range(rank):
        num = monomials[degree].shape[0]
        raised.append(
            np.array(
                [
                    _get_monomial_indices(
                        np.concatenate([monomials[degree], np.full((num, 1), a)], axis=1),
                        monomials[degree + 1],
                        dim,
                    )
                    for a in range(dim)
                ]
            )
        )
        parents.append(
            _get_monomial_indices(monomials[degree + 1][:, :-1], monomials[degree], dim)
        )
        lasts.append(monomials[degree + 1][:, -1])

    # projection[i, j]: coefficient of the i-th monomial in the average of the j-th monomial
    # over the group
    num_monomials = monomials[rank].shape[0]
    projection = np.zeros((num_monomials, num_monomials), dtype=rep.dtype)
    for matrix in rep:
        # action[:, j]: coefficients of the j-th monomial of the current degree operated by
        # `matrix`, which substitutes the b-th variable with sum_a matrix[a, b] * (a-th variable)
        action = np.ones((1, 1), dtype=rep.dtype)
        for degree in range(rank):
            columns = action[:, parents[degree]]
            action = np.zeros((columns.shape[1], columns.shape[1]), dtype=rep.dtype)
            for a in range(dim):
                action[raised[degree][a]] += matrix[a, lasts[degree]][None, :] * columns
        projection += action
    projection /= order

    num_tensors = np.trace(projection)
    if not np.isclose(num_tensors, np.around(num_tensors), atol=atol):
        warn("Trace of projection onto invariant tensors should be an integer.")

    # positions[n]: monomial for the n-th component of flattened tensor
    components = np.indices((dim,) * rank).reshape(rank, -1).T
    positions = _get_monomial_indices(components, monomials[rank], dim)
    # A coefficient of monomial is the sum of the tensor components for it. Rescale coefficients
    # so that their inner product is equal to that of tensors.
    scale = np.sqrt(np.bincount(positions, minlength=num_monomials))
    basis = orthonormalize_with_pivoting(
        (projection * scale[None, :] / scale[:, None]).T,
        atol=atol,
        max_rank=np.around(np.real(num_tensors)).astype(int),
    )

    return [(coeffs / scale)[positions].reshape((dim,) * rank) for coeffs in basis]


def _get_monomial_indices(indices: NDArrayInt, monomials: NDArrayInt, dim: int) -> NDArrayInt:
    """Return positions in ``monomials`` of monomials specified by indices of variables.

    Parameters
    ----------
    indices: array, (num, degree)
        Indices of variables in any order
    monomials: array, (num_monomials, degree)
        Ascending indices of variables in lexicographic order
    dim: int
        Number of variables
    """
    weights = dim ** np.arange(monomials.shape[1] - 1, -1, -1)
    return np.searchsorted(monomials @ weights, np.sort(indices, axis=1) @ weights)
