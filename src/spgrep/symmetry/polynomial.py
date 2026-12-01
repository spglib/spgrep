"""Compressed polynomial spaces for translation-trivial space-group representations.

These APIs apply at Gamma. They do not import nonzero-wave-vector small
representations or remove their translation phases.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from itertools import combinations_with_replacement
from math import factorial, prod, sqrt
from operator import index
from typing import Literal, TypeAlias

import numpy as np
from numpy.typing import ArrayLike

from spgrep.symmetry.context import SpaceGroupContext, _readonly
from spgrep.utils import NDArrayComplex, NDArrayFloat

Matrix: TypeAlias = NDArrayFloat | NDArrayComplex
Coordinates: TypeAlias = Literal[
    "abstract", "cartesian", "direct_fractional", "reciprocal_fractional"
]


@dataclass(frozen=True)
class CoordinateBasis:
    """Coordinates of the input space; the representation supplies its crystal frame."""

    dimension: int
    coordinates: Coordinates = "abstract"

    def __post_init__(self) -> None:
        if isinstance(self.dimension, bool) or index(self.dimension) <= 0:
            raise ValueError("dimension must be a positive integer.")
        if self.coordinates not in (
            "abstract",
            "cartesian",
            "direct_fractional",
            "reciprocal_fractional",
        ):
            raise ValueError("Unknown coordinate convention.")
        if self.coordinates != "abstract" and self.dimension != 3:
            raise ValueError("Spatial vector coordinates require dimension three.")


@dataclass(frozen=True, eq=False)
class SymmetricPowerBasis:
    """Normalized symmetric tensors, ordered by nondecreasing index sequences.

    ``evaluate(x)[alpha] = sqrt(d! / prod(alpha_i!)) * prod(x_i**alpha_i)``.
    The input uses coordinates of ``base``, even if ``base`` is itself a symmetric
    power. Evaluation never recursively substitutes rank-one tensors.
    """

    base: CoordinateBasis | SymmetricPowerBasis
    degree: int
    exponents: tuple[tuple[int, ...], ...] = field(init=False)
    scales: NDArrayFloat = field(init=False, repr=False)
    _words: tuple[tuple[tuple[int, ...], ...], ...] = field(init=False, repr=False)

    def __post_init__(self) -> None:
        if isinstance(self.degree, bool) or index(self.degree) < 0:
            raise ValueError("degree must be a nonnegative integer.")
        degree = index(self.degree)
        words = tuple(
            tuple(combinations_with_replacement(range(self.base.dimension), d))
            for d in range(degree + 1)
        )
        exponents = tuple(
            tuple(word.count(i) for i in range(self.base.dimension)) for word in words[-1]
        )
        scales = np.array(
            [sqrt(factorial(degree) // prod(factorial(a) for a in alpha)) for alpha in exponents]
        )
        object.__setattr__(self, "degree", degree)
        object.__setattr__(self, "exponents", exponents)
        object.__setattr__(self, "scales", _readonly(scales))
        object.__setattr__(self, "_words", words)

    @property
    def dimension(self) -> int:
        """Number of compressed coordinates, ``binom(n + d - 1, d)``."""
        return len(self.exponents)

    def evaluate(self, components: ArrayLike) -> Matrix:
        """Return normalized monomials at one point in the base coordinates."""
        x = np.asarray(components)
        if x.shape != (self.base.dimension,) or not np.all(np.isfinite(x)):
            raise ValueError("components must be a finite vector in the base coordinates.")
        return self.scales * np.prod(x[None, :] ** np.array(self.exponents), axis=1)

    def _action(self, matrix: Matrix) -> Matrix:
        action = np.ones((1, 1), dtype=matrix.dtype)
        for previous, current in zip(self._words[:-1], self._words[1:]):
            previous_indices = {word: i for i, word in enumerate(previous)}
            current_indices = {word: i for i, word in enumerate(current)}
            parents = [previous_indices[word[:-1]] for word in current]
            last = [word[-1] for word in current]
            columns = action[:, parents]
            action = np.zeros((len(current), len(current)), dtype=matrix.dtype)
            for a in range(self.base.dimension):
                raised = [current_indices[tuple(sorted((*word, a)))] for word in previous]
                action[raised] += columns * matrix[a, last][None, :]
        return action * self.scales[None, :] / self.scales[:, None]


@dataclass(frozen=True, eq=False, init=False)
class GammaRepresentation:
    """A representation whose primitive lattice translations act as the identity.

    Matrix index ``i`` refers to ``context`` representative ``i``. Construction
    checks the ordinary quotient multiplication law. Passing phase-stripped
    matrices of a nonzero-wave-vector irrep does not make it a Gamma representation;
    callers must supply a genuinely translation-trivial action.
    """

    context: SpaceGroupContext
    matrices: Matrix
    basis: CoordinateBasis | SymmetricPowerBasis

    def __init__(self, context: SpaceGroupContext, matrices: ArrayLike) -> None:
        array = np.asarray(matrices, dtype=complex if np.iscomplexobj(matrices) else float)
        if (
            array.ndim != 3
            or array.shape[0] != context.order
            or array.shape[1] != array.shape[2]
            or array.shape[1] == 0
            or not np.all(np.isfinite(array))
        ):
            raise ValueError("matrices must be finite with shape (order, dim, dim), dim > 0.")
        if not np.allclose(
            array[context.identity_index], np.eye(array.shape[1]), atol=context.atol, rtol=0
        ):
            raise ValueError("The identity representative must act as the identity at Gamma.")
        for i, matrix in enumerate(array):
            if not np.allclose(
                matrix @ array, array[context.product_table[i]], atol=context.atol, rtol=0
            ):
                raise ValueError("Matrices do not obey the Gamma quotient multiplication law.")
        object.__setattr__(self, "context", context)
        object.__setattr__(self, "matrices", _readonly(array))
        object.__setattr__(self, "basis", CoordinateBasis(array.shape[1]))

    @classmethod
    def _from_validated(
        cls,
        context: SpaceGroupContext,
        matrices: Matrix,
        basis: CoordinateBasis | SymmetricPowerBasis,
    ) -> GammaRepresentation:
        result = object.__new__(cls)
        object.__setattr__(result, "context", context)
        object.__setattr__(result, "matrices", _readonly(matrices))
        object.__setattr__(result, "basis", basis)
        return result

    @classmethod
    def polar_vector(
        cls,
        context: SpaceGroupContext,
        *,
        coordinates: Literal["fractional", "cartesian"] = "cartesian",
    ) -> GammaRepresentation:
        """Create the polar-vector action in direct fractional or Cartesian coordinates."""
        if coordinates == "fractional":
            matrices = context.rotations.astype(float)
            kind: Coordinates = "direct_fractional"
        elif coordinates == "cartesian":
            c = context.frame.lattice.T
            matrices = c @ context.rotations @ np.linalg.inv(c)
            kind = "cartesian"
        else:
            raise ValueError("coordinates must be 'fractional' or 'cartesian'.")
        return cls._from_validated(context, matrices, CoordinateBasis(3, kind))

    @classmethod
    def reciprocal_vector(
        cls,
        context: SpaceGroupContext,
        *,
        coordinates: Literal["fractional", "cartesian"] = "fractional",
    ) -> GammaRepresentation:
        """Create a reciprocal-vector variable with trivial translation action.

        This is not a Bloch wave-vector label. Fractional components transform by
        the inverse transpose of the direct rotation, without wrapping modulo one.
        """
        if coordinates == "cartesian":
            return cls.polar_vector(context, coordinates="cartesian")
        if coordinates != "fractional":
            raise ValueError("coordinates must be 'fractional' or 'cartesian'.")
        matrices = np.linalg.inv(context.rotations).transpose(0, 2, 1)
        return cls._from_validated(context, matrices, CoordinateBasis(3, "reciprocal_fractional"))

    @classmethod
    def trivial(
        cls, context: SpaceGroupContext, *, scalar: Literal["real", "complex"] = "real"
    ) -> GammaRepresentation:
        """Create a scalar output on the same ordered context."""
        if scalar not in ("real", "complex"):
            raise ValueError("scalar must be 'real' or 'complex'.")
        return cls._from_validated(
            context,
            np.ones((context.order, 1, 1), dtype=complex if scalar == "complex" else float),
            CoordinateBasis(1),
        )

    @property
    def dimension(self) -> int:
        """Dimension of the representation space."""
        return self.basis.dimension

    def complexify(self) -> GammaRepresentation:
        """Explicitly extend real scalars to complex scalars without changing the basis."""
        return self._from_validated(self.context, self.matrices.astype(complex), self.basis)

    def sym(self, degree: int) -> GammaRepresentation:
        """Construct a symmetric power directly in compressed coordinates."""
        basis = SymmetricPowerBasis(self.basis, degree)
        matrices = np.array([basis._action(matrix) for matrix in self.matrices])
        return self._from_validated(self.context, matrices, basis)

    def invariant_basis(self, *, atol: float = 1e-8, rtol: float = 1e-7) -> InvariantBasis:
        """Return fixed vectors as columns, with their maximum absolute residual.

        These are tensors in this space, not scalar polynomial coefficients in its
        dual. Use ``intertwiner_basis(trivial)`` for invariant polynomial coefficients.
        """
        projector = np.mean(self.matrices, axis=0)
        vectors = _image(projector, atol, rtol)
        actual = self.matrices @ vectors
        residual = _check_residual(actual, vectors, atol, rtol)
        return InvariantBasis(self, _readonly(vectors), residual, atol, rtol)

    def intertwiner_basis(
        self, target: GammaRepresentation, *, atol: float = 1e-8, rtol: float = 1e-7
    ) -> IntertwinerBasis:
        """Return maps ``A`` satisfying ``A @ source[g] == target[g] @ A``.

        The dense projector has ``(source.dimension * target.dimension)**2``
        entries. This initial solver is intended for small output representations.
        """
        if self.context is not target.context:
            raise ValueError("Source and target must share the same space-group context.")
        if np.iscomplexobj(self.matrices) != np.iscomplexobj(target.matrices):
            raise ValueError("Use complexify() explicitly before mixing real and complex scalars.")
        size = self.dimension * target.dimension
        projector = np.zeros((size, size), dtype=self.matrices.dtype)
        for source_matrix, target_matrix in zip(self.matrices, target.matrices):
            projector += np.kron(np.linalg.inv(source_matrix).T, target_matrix)
        projector /= self.context.order
        vectors = _image(projector, atol, rtol)
        maps = vectors.T.reshape((-1, self.dimension, target.dimension)).transpose(0, 2, 1)
        residual = 0.0
        for source_matrix, target_matrix in zip(self.matrices, target.matrices):
            residual = max(
                residual, _check_residual(maps @ source_matrix, target_matrix @ maps, atol, rtol)
            )
        return IntertwinerBasis(self, target, _readonly(maps), residual, atol, rtol)


def _image(projector: Matrix, atol: float, rtol: float) -> Matrix:
    if not np.isfinite(atol) or not np.isfinite(rtol) or atol <= 0 or rtol < 0:
        raise ValueError("atol must be positive and rtol nonnegative, both finite.")
    columns, singular_values, _ = np.linalg.svd(projector, full_matrices=False)
    rank = int(np.count_nonzero(singular_values > atol + rtol * singular_values[0]))
    trace = np.trace(projector)
    if not np.isclose(trace, rank, atol=atol, rtol=rtol):
        raise ValueError(
            "Projector rank and character dimension disagree at the chosen tolerance."
        )
    return columns[:, :rank]


def _check_residual(actual: Matrix, expected: Matrix, atol: float, rtol: float) -> float:
    if not np.allclose(actual, expected, atol=atol, rtol=rtol):
        raise ValueError(
            "The computed basis does not satisfy equivariance at the chosen tolerance."
        )
    return float(np.max(np.abs(actual - expected), initial=0))


@dataclass(frozen=True, eq=False)
class InvariantBasis:
    """Fixed vectors stored as columns in ``representation.basis`` coordinates."""

    representation: GammaRepresentation
    vectors: Matrix
    residual: float
    atol: float
    rtol: float


@dataclass(frozen=True, eq=False)
class IntertwinerBasis:
    """Independent maps with shape ``(number_of_maps, target_dim, source_dim)``."""

    source: GammaRepresentation
    target: GammaRepresentation
    maps: Matrix
    residual: float
    atol: float
    rtol: float

    def monomial_coefficients(self) -> Matrix:
        """Convert maps from a symmetric power to ordinary monomial coefficients.

        The last axis follows ``source.basis.exponents``. Nested powers are
        polynomials in the immediate base coordinates, not in the original vector.
        """
        if not isinstance(self.source.basis, SymmetricPowerBasis):
            raise TypeError("Monomial conversion requires a symmetric-power source.")
        return self.maps * self.source.basis.scales

    def evaluate(self, components: ArrayLike) -> Matrix:
        """Evaluate each polynomial, returning shape ``(number_of_maps, target_dim)``."""
        if not isinstance(self.source.basis, SymmetricPowerBasis):
            raise TypeError("Polynomial evaluation requires a symmetric-power source.")
        return self.maps @ self.source.basis.evaluate(components)
