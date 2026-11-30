from __future__ import annotations

import numpy as np

from spgrep._constants import ATOL, MAX_NUM_RANDOM_GENERATIONS
from spgrep.utils import NDArrayComplex, NDArrayFloat, nroot

from .representation import get_intertwiner


def get_physically_irrep(
    irrep: NDArrayComplex,
    indicator: int,
    atol: float = ATOL,
    max_num_random_generations: int = MAX_NUM_RANDOM_GENERATIONS,
) -> NDArrayFloat:
    """Compute physically irreducible representation (over real number) from given unitary irrep over complex number.

    Parameters
    ----------
    irrep: array, (order, dim, dim)
        Unitary (projective) irrep
    indicator: int
        Frobenius-Schur indicator: -1, 0, or 1
    atol: float
        Relative tolerance to compare
    max_num_random_generations: int
        Maximum number of trials to generate random matrix

    Returns
    -------
    real_irrep: array, (order, dim2, dim2)
        Physically irreducible representation composed of `irrep` and its conjugated irrep
        When `indicator==1`, `dim2 == dim`.
        When `indicator==-1` or `indicator==0`, `dim2 == 2 * dim`.
    """
    order = irrep.shape[0]
    dim = irrep.shape[1]

    # Assume kpoint is commensurated
    if indicator == 1:
        # Intertwiner with determinant=1: D(g) U = U D(g)^*.
        # U is unitary, and symmetric (U^T = U) because the indicator is 1.
        conj_irrep = np.conj(irrep)
        U = get_intertwiner(
            irrep, conj_irrep, atol=atol, max_num_random_generations=max_num_random_generations
        )

        # Square root of intertwiner: with U = S diag(eigvals) S^T for real orthogonal S,
        #   T = S diag(sqrt(eigvals)) S^T
        # satisfies T T = U, and T is symmetric and unitary, so T^{-1} = T^*.
        eigvals, S = _diagonalize_symmetric_unitary(U, atol=atol)
        T = S @ np.diag([nroot(eigval, 2) for eigval in eigvals]) @ S.T
        assert np.allclose(T @ T, U, atol=atol), "T is not square root of intertwiner."

        # T^* D(g) T is real:
        #   (T^* D(g) T)^* = T D(g)^* T^* = T (U^{-1} D(g) U) T^* = T^{-1} D(g) T = T^* D(g) T
        real_irrep = np.real(np.einsum("il,klm,mj->kij", np.conj(T), irrep, T, optimize="greedy"))

    elif indicator in [-1, 0]:
        real_irrep = np.empty((order, 2 * dim, 2 * dim), dtype=np.float64)
        # [ [Re D(g),  Im D(g)]
        #   [-Im D(g), Re D(g)] ]
        real_irrep[:, :dim, :dim] = np.real(irrep)
        real_irrep[:, :dim, dim:] = np.imag(irrep)
        real_irrep[:, dim:, :dim] = -np.imag(irrep)
        real_irrep[:, dim:, dim:] = np.real(irrep)

    return real_irrep


def _diagonalize_symmetric_unitary(
    U: NDArrayComplex, atol: float = ATOL
) -> tuple[NDArrayComplex, NDArrayFloat]:
    r"""Diagonalize symmetric unitary matrix ``U`` with a real orthogonal matrix.

    Write $\mathbf{U} = \mathbf{A} + i\mathbf{B}$ with real matrices $\mathbf{A}$ and $\mathbf{B}$.
    Because $\mathbf{U}^{\top} = \mathbf{U}$, both are symmetric.
    Because $\mathbf{U}$ is unitary,

    $$
    \mathbf{1} = \mathbf{U} \mathbf{U}^{\dagger}
        = (\mathbf{A} + i\mathbf{B})(\mathbf{A} - i\mathbf{B})
        = \mathbf{A}^{2} + \mathbf{B}^{2} + i (\mathbf{B}\mathbf{A} - \mathbf{A}\mathbf{B}),
    $$

    so $\mathbf{A}\mathbf{B} = \mathbf{B}\mathbf{A}$ and $\mathbf{A}^{2} + \mathbf{B}^{2} = \mathbf{1}$.
    Commuting real symmetric matrices share a real orthogonal matrix $\mathbf{S}$ of eigenvectors,

    $$
    \mathbf{S}^{\top} \mathbf{A} \mathbf{S} = \mathrm{diag}(a_{1}, \dots, a_{d}), \quad
    \mathbf{S}^{\top} \mathbf{B} \mathbf{S} = \mathrm{diag}(b_{1}, \dots, b_{d}), \quad
    \mathbf{S}^{\top} \mathbf{U} \mathbf{S} = \mathrm{diag}(a_{1} + i b_{1}, \dots, a_{d} + i b_{d}).
    $$

    ``np.linalg.eig(U)`` does not give such $\mathbf{S}$ when eigenvalues of $\mathbf{U}$ are
    degenerate, because it may return any basis of a degenerate eigenspace, neither real nor
    orthogonal.

    Parameters
    ----------
    U: array, (dim, dim)
        Symmetric unitary matrix
    atol: float
        Absolute tolerance to distinguish eigenvalues of the real part of ``U``

    Returns
    -------
    eigvals: array, (dim, )
        Eigenvalues $a_{i} + i b_{i}$
    eigvecs: array, (dim, dim)
        Real orthogonal matrix $\mathbf{S}$ with ``eigvecs.T @ U @ eigvecs == np.diag(eigvals)``
    """
    # Eigenvectors V of A = Re U, with eigenvalues a_i in ascending order
    real_eigvals, eigvecs = np.linalg.eigh(np.real(U))

    # Let V_a be the columns of V for an eigenvalue a of A. A B = B A gives A (B V_a) = a (B V_a),
    # so B maps the eigenspace to itself: B V_a = V_a (V_a^T B V_a). When the eigenspace is
    # degenerate, V_a^T B V_a need not be diagonal (its eigenvalues are +-sqrt(1 - a^2)).
    # With V_a^T B V_a = Q diag(b) Q^T, the columns of V_a Q are eigenvectors of both A and B.
    boundaries = np.flatnonzero(np.diff(real_eigvals) > atol) + 1
    blocks = []
    for block in np.split(eigvecs, boundaries, axis=1):
        _, mixing = np.linalg.eigh(block.T @ np.imag(U) @ block)
        blocks.append(block @ mixing)
    eigvecs = np.concatenate(blocks, axis=1)

    # a_i + i b_i = s_i^T U s_i for the i-th column s_i of S
    eigvals = np.einsum("ji,jk,ki->i", eigvecs, U, eigvecs, optimize="greedy")
    return eigvals, eigvecs
