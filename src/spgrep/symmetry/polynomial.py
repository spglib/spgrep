"""Compressed polynomial spaces at Gamma and on single-sector little groups."""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass, field
from itertools import combinations_with_replacement
from math import factorial, prod, sqrt
from operator import index
from typing import Generic, Literal, TypeAlias, cast

import numpy as np
from numpy.typing import ArrayLike, NDArray
from typing_extensions import TypeVar

from spgrep.rep.representation import get_direct_product
from spgrep.symmetry.context import SpaceGroupContext, WaveVector, _readonly
from spgrep.utils import NDArray3D, NDArrayComplex, NDArrayFloat, NDArrayInt

Matrix: TypeAlias = NDArrayFloat | NDArrayComplex
_ScalarT = TypeVar("_ScalarT", np.float64, np.complex128)
Coordinates: TypeAlias = Literal[
    "abstract", "cartesian", "direct_fractional", "reciprocal_fractional"
]


@dataclass(frozen=True)
class CoordinateBasis:
    """Coordinates of the input space; the representation supplies its crystal frame."""

    dimension: int
    """Positive number of coordinates in the input space."""

    coordinates: Coordinates = "abstract"
    """Coordinate convention: abstract, Cartesian, direct fractional, or reciprocal fractional.

    All spatial conventions require dimension three. Fractional coordinates refer
    to the crystal frame attached to the representation's context.
    """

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

    base: Basis
    """Immediate input basis whose components are independent polynomial variables."""

    degree: int
    """Nonnegative homogeneous polynomial degree; zero gives a one-dimensional scalar space."""

    exponents: tuple[tuple[int, ...], ...] = field(init=False)
    """Monomial exponent tuples, one per compressed coordinate.

    Each tuple has length ``base.dimension`` and sums to ``degree``. Ordering follows
    nondecreasing index sequences; for two variables at degree two it is
    ``((2, 0), (1, 1), (0, 2))``.
    """

    scales: NDArrayFloat = field(init=False, repr=False)
    """Immutable normalization factors of shape ``(dimension,)``, aligned with ``exponents``.

    For exponent tuple ``alpha``, the factor is ``sqrt(degree! / prod(alpha_i!))``.
    Multiplying ordinary monomials by these factors gives the compressed coordinates.
    """

    _words: tuple[tuple[tuple[int, ...], ...], ...] = field(init=False, repr=False)
    """Nondecreasing index sequences for each degree from zero through ``degree``.

    Used internally to construct compressed actions without expanding full tensors.
    """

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

    def _action(self, matrix: NDArray[_ScalarT]) -> NDArray[_ScalarT]:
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
                action[raised] += np.multiply(
                    columns, matrix[a, last][None, :], dtype=matrix.dtype
                )
        return np.divide(action * self.scales[None, :], self.scales[:, None], dtype=matrix.dtype)


@dataclass(frozen=True, eq=False)
class TensorProductBasis:
    """Ordered product of two coordinate spaces, with the right index varying fastest."""

    left: Basis
    """Basis of the left factor, indexing the outer blocks of coordinates."""

    right: Basis
    """Basis of the right factor, indexing coordinates within each block."""

    @property
    def dimension(self) -> int:
        """Number of ordered pairs of factor coordinates."""
        return self.left.dimension * self.right.dimension

    def evaluate(self, left: ArrayLike, right: ArrayLike) -> Matrix:
        """Form a pure tensor from vectors expressed in the two factor bases."""
        x, y = np.asarray(left), np.asarray(right)
        if x.shape != (self.left.dimension,) or y.shape != (self.right.dimension,):
            raise ValueError("Supply one coordinate vector of the correct dimension per factor.")
        if not np.all(np.isfinite(x)) or not np.all(np.isfinite(y)):
            raise ValueError("Factor coordinates must be finite.")
        return np.multiply.outer(x, y, dtype=np.result_type(x, y, np.float64)).ravel()


Basis: TypeAlias = CoordinateBasis | SymmetricPowerBasis | TensorProductBasis
_BasisT_co = TypeVar("_BasisT_co", bound=Basis, covariant=True, default=Basis)
_NewBasisT = TypeVar("_NewBasisT", bound=Basis)


@dataclass(frozen=True, eq=False, init=False)
class GammaRepresentation(Generic[_BasisT_co]):
    """A representation whose primitive lattice translations act as the identity.

    Matrix index ``i`` refers to ``context`` representative ``i``. Construction
    checks the ordinary quotient multiplication law. Passing phase-stripped
    matrices of a nonzero-wave-vector irrep does not make it a Gamma representation;
    callers must supply a genuinely translation-trivial action.
    """

    context: SpaceGroupContext
    """Ordered primitive space-group context shared by compatible representations."""

    matrices: NDArray3D[np.float64] | NDArray3D[np.complex128]
    """Immutable real or complex action matrices of shape ``(context.order, dimension, dimension)``.

    Matrix ``i`` acts on coordinate columns in ``basis`` and corresponds to context
    representative ``i``. Primitive lattice translations act trivially.
    """

    basis: _BasisT_co
    """Coordinate layout and normalization used by the action matrices."""

    def __init__(
        self: GammaRepresentation[CoordinateBasis], context: SpaceGroupContext, matrices: ArrayLike
    ) -> None:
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
        basis: _NewBasisT,
    ) -> GammaRepresentation[_NewBasisT]:
        result = cast(GammaRepresentation[_NewBasisT], object.__new__(cls))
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
    ) -> GammaRepresentation[CoordinateBasis]:
        """Create the polar-vector action in direct fractional or Cartesian coordinates."""
        if coordinates == "fractional":
            matrices = context.rotations.astype(float)
            kind: Coordinates = "direct_fractional"
        elif coordinates == "cartesian":
            matrices = context.frame.rotation_to_cartesian(context.rotations)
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
    ) -> GammaRepresentation[CoordinateBasis]:
        """Create a reciprocal-vector variable with trivial translation action.

        This is not a Bloch wave-vector label. Fractional components transform by
        the inverse transpose of the direct rotation, without wrapping modulo one.
        """
        if coordinates == "cartesian":
            return cls.polar_vector(context, coordinates="cartesian")
        if coordinates != "fractional":
            raise ValueError("coordinates must be 'fractional' or 'cartesian'.")
        matrices = context.reciprocal_rotations.astype(float)
        return cls._from_validated(context, matrices, CoordinateBasis(3, "reciprocal_fractional"))

    @classmethod
    def trivial(
        cls, context: SpaceGroupContext, *, scalar: Literal["real", "complex"] = "real"
    ) -> GammaRepresentation[CoordinateBasis]:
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

    def complexify(self) -> GammaRepresentation[_BasisT_co]:
        """Explicitly extend real scalars to complex scalars without changing the basis."""
        return self._from_validated(self.context, self.matrices.astype(complex), self.basis)

    def sym(self, degree: int) -> GammaRepresentation[SymmetricPowerBasis]:
        """Construct a symmetric power directly in compressed coordinates."""
        basis = SymmetricPowerBasis(self.basis, degree)
        matrices = np.array([basis._action(matrix) for matrix in self.matrices])
        return self._from_validated(self.context, matrices, basis)

    def restrict_to_subspace(self, embedding: ArrayLike) -> GammaSubrepresentation:
        """Restrict the action to the span of the supplied independent basis columns.

        The columns use this representation's coordinates. For an externally
        reduced continuous symmetry, supply its fixed space here. This method
        checks closure under the finite Gamma action.
        """
        return GammaSubrepresentation(self, embedding)

    def __matmul__(self, other: GammaRepresentation) -> GammaRepresentation[TensorProductBasis]:
        """Return the tensor product on the same ordered Gamma domain and scalar field."""
        if not isinstance(other, GammaRepresentation):
            return NotImplemented
        if self.context is not other.context:
            raise ValueError("Product factors must share the same space-group context.")
        if np.iscomplexobj(self.matrices) != np.iscomplexobj(other.matrices):
            raise ValueError("Use complexify() explicitly before mixing real and complex scalars.")
        return self._from_validated(
            self.context,
            get_direct_product(self.matrices, other.matrices),
            TensorProductBasis(self.basis, other.basis),
        )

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
        if not isinstance(target, GammaRepresentation):
            raise TypeError("A Gamma representation requires a Gamma target.")
        if self.context is not target.context:
            raise ValueError("Source and target must share the same space-group context.")
        if np.iscomplexobj(self.matrices) != np.iscomplexobj(target.matrices):
            raise ValueError("Use complexify() explicitly before mixing real and complex scalars.")
        return _intertwiner_basis(self, target, atol, rtol)


@dataclass(frozen=True, eq=False, init=False)
class GammaSubrepresentation:
    """A validated invariant subspace of a Gamma representation in user coordinates.

    The smallest singular value of the embedding must exceed the largest times
    the context tolerance. Closure is checked on orthonormal columns, with that
    same absolute tolerance. The reduced action uses the original columns.
    """

    parent: GammaRepresentation
    """Representation defining the ambient coordinates and finite group action."""

    embedding: Matrix
    """Immutable matrix B whose columns embed the supplied basis in the parent space."""

    representation: GammaRepresentation
    """Reduced action satisfying B D_reduced(g) = D_parent(g) B for every operation."""

    def __init__(self, parent: GammaRepresentation, embedding: ArrayLike) -> None:
        if not isinstance(parent, GammaRepresentation):
            raise TypeError("Restriction requires a Gamma representation.")
        if np.iscomplexobj(embedding) and not np.iscomplexobj(parent.matrices):
            raise ValueError("Use complexify() before supplying a complex embedding.")
        b = np.asarray(embedding, dtype=parent.matrices.dtype)
        if b.ndim != 2 or b.shape[0] != parent.dimension or not 0 < b.shape[1] <= b.shape[0]:
            raise ValueError(
                "Expected an embedding of shape (parent dimension, subspace dimension > 0)."
            )
        if not np.all(np.isfinite(b)):
            raise ValueError("Embedding entries must be finite.")

        # Test closure on an orthonormal basis so rescaling B cannot hide leakage.
        q, s, vh = np.linalg.svd(b, full_matrices=False)
        atol = parent.context.atol
        if s[-1] <= atol * s[0]:
            raise ValueError("Embedding must have full column rank at the context tolerance.")
        images = parent.matrices @ q
        action_in_q = q.conj().T @ images
        if not np.allclose(q @ action_in_q, images, atol=atol, rtol=0):
            raise ValueError("The supplied subspace is not invariant under the parent action.")

        # B = s[0] * Q C. Return C^-1 D_Q C in the original columns of B.
        change = (s / s[0])[:, None] * vh
        reduced = np.linalg.solve(change, action_in_q @ change)
        scaled_embedding = b / s[0]
        if not np.allclose(
            scaled_embedding @ reduced, parent.matrices @ scaled_embedding, atol=atol, rtol=0
        ):
            raise ValueError("Reduced action is unstable in the supplied basis.")
        representation = GammaRepresentation(parent.context, reduced)
        object.__setattr__(self, "parent", parent)
        object.__setattr__(self, "embedding", _readonly(b))
        object.__setattr__(self, "representation", representation)

    def invariant_basis(self, *, atol: float = 1e-8, rtol: float = 1e-7) -> InvariantBasis:
        """Return fixed vectors in the supplied basis. Lift them with embedding @ result.vectors."""
        return self.representation.invariant_basis(atol=atol, rtol=rtol)


@dataclass(frozen=True, eq=False, init=False)
class LittleGroupRepresentation:
    """Complex linear action on one Bloch sector of a specified little group.

    Pass a wave vector and one small representation with its operation mapping
    from `get_spacegroup_irreps_from_primitive_symmetry(real=False)`. Matrices
    include the phases of the supplied space-group representatives. Symmetric
    powers keep the original little group even when the new sector has a larger
    stabilizer. The resulting maps describe polynomials on this one star arm.
    """

    sector: WaveVector
    """Bloch label defining the action of primitive translations on every component."""

    mapping_little_group: NDArrayInt
    """Indices of the acting representatives in ascending parent-context order."""

    matrices: NDArrayComplex
    """Complex action matrices of shape `(little_group_order, dimension, dimension)` in mapping order."""

    basis: CoordinateBasis | SymmetricPowerBasis
    """Input coordinates or the normalized monomial basis of a symmetric power."""

    def __init__(
        self, sector: WaveVector, matrices: ArrayLike, *, mapping_little_group: ArrayLike
    ) -> None:
        context = sector.context
        indices = sector.mapping_little_group
        mapping = np.asarray(mapping_little_group)
        if (
            mapping.dtype.kind not in "iu"
            or mapping.shape != indices.shape
            or not np.array_equal(np.sort(mapping), indices)
        ):
            raise ValueError("mapping_little_group must index every little-group operation once.")
        array = np.asarray(matrices, dtype=complex)
        if (
            array.ndim != 3
            or array.shape[0] != len(indices)
            or array.shape[1] == 0
            or array.shape[1] != array.shape[2]
            or not np.all(np.isfinite(array))
        ):
            raise ValueError("Expected finite square matrices in the supplied operation order.")
        array = array[np.argsort(mapping)]
        identity = context.identity_index
        identity_phase = sector.translation_phase(context.translations[identity])
        if not np.allclose(
            array[np.searchsorted(indices, identity)],
            identity_phase * np.eye(array.shape[1]),
            atol=context.atol,
            rtol=0,
        ):
            raise ValueError("Identity representative has the wrong translation action.")
        products = context.product_table[np.ix_(indices, indices)]
        local = np.searchsorted(indices, products)
        if np.any(local >= len(indices)) or not np.array_equal(indices[local], products):
            raise ValueError("Wave-vector stabilizer is not closed at the context tolerance.")
        factors = sector.factor_system
        for i, matrix in enumerate(array):
            if not np.allclose(
                matrix @ array,
                factors[i, :, None, None] * array[local[i]],
                atol=context.atol,
                rtol=0,
            ):
                raise ValueError("Small matrices violate the space-group translation-carry law.")
        object.__setattr__(self, "sector", sector)
        object.__setattr__(self, "mapping_little_group", _readonly(indices))
        object.__setattr__(self, "matrices", _readonly(array))
        object.__setattr__(self, "basis", CoordinateBasis(array.shape[1]))

    @property
    def dimension(self) -> int:
        """Number of coordinates on this star arm."""
        return self.basis.dimension

    def sym(self, degree: int) -> LittleGroupRepresentation:
        """Take a symmetric power on the same operations, with sector `degree * k`."""
        basis = SymmetricPowerBasis(self.basis, degree)
        result = object.__new__(LittleGroupRepresentation)
        object.__setattr__(
            result,
            "sector",
            WaveVector(self.sector.context, basis.degree * self.sector.fractional),
        )
        object.__setattr__(result, "mapping_little_group", self.mapping_little_group)
        object.__setattr__(result, "basis", basis)
        object.__setattr__(
            result, "matrices", _readonly(np.array([basis._action(m) for m in self.matrices]))
        )
        return result

    def intertwiner_basis(
        self, target: LittleGroupRepresentation, *, atol: float = 1e-8, rtol: float = 1e-7
    ) -> IntertwinerBasis:
        """Compute maps on the common little group, including lattice translations.

        For scalar output use the degree-zero power of the input. Inequivalent
        translation sectors give an empty basis. For equivalent sectors the
        representative multipliers must cancel before averaging on map space.
        """
        if not isinstance(target, LittleGroupRepresentation):
            raise TypeError("A little-group representation requires a little-group target.")
        context = self.sector.context
        indices = self.mapping_little_group
        if context is not target.sector.context or not np.array_equal(
            indices, target.mapping_little_group
        ):
            raise ValueError(
                "Representations must share the same context and little-group domain."
            )
        if not self.sector.is_equivalent(target.sector):
            _validate_tolerances(atol, rtol)
            maps = np.empty((0, target.dimension, self.dimension), dtype=complex)
            return IntertwinerBasis(self, target, _readonly(maps), 0.0, atol, rtol)
        carries = context.translation_carries[np.ix_(indices, indices)]
        delta = self.sector.fractional - target.sector.fractional
        if not np.allclose(np.exp(-2j * np.pi * (carries @ delta)), 1, atol=context.atol, rtol=0):
            raise ValueError("Little-group multipliers do not cancel at the context tolerance.")
        return _intertwiner_basis(self, target, atol, rtol)


def _intertwiner_basis(
    source: GammaRepresentation | LittleGroupRepresentation,
    target: GammaRepresentation | LittleGroupRepresentation,
    atol: float,
    rtol: float,
) -> IntertwinerBasis:
    """Compute a basis of intertwining maps by averaging over the finite quotient.

    Let U_g and W_g be the source and target matrices for the same representative
    g. A map A intertwines them when A U_g = W_g A. Equivalently, A is fixed by
    the action A -> W_g A U_g^{-1}. For a little group, the caller has already
    checked that the translation characters agree and the multipliers cancel,
    so this action descends to the finite quotient H.

    1. Stack the columns of A into a vector. In these coordinates the action
       has matrix kron(U_g^{-T}, W_g), where the transpose is an ordinary
       transpose even for complex matrices. Average these matrices over H to
       obtain the Reynolds projector P. Its image is the space of fixed maps.
    2. Extract an orthonormal basis for the image from the left singular vectors
       of P whose singular values exceed atol + rtol * s_max. This works for
       oblique projectors as well. Check the numerical rank against trace(P),
       since the trace of an idempotent equals its rank.
    3. Unstack each vector column by column into a (target_dim, source_dim)
       map. Check A U_g against W_g A entrywise for every map and representative
       using atol and rtol. Return the maps and the largest absolute entry of
       their differences, or zero residual when the basis is empty.
    """
    size = source.dimension * target.dimension
    projector = np.zeros((size, size), dtype=source.matrices.dtype)
    if isinstance(source, GammaRepresentation):
        # At Gamma the inverse representative acts by the inverse matrix.
        inverses = (source.matrices[i] for i in source.context.inverse_indices)
    else:
        # A little-group inverse representative can differ by a Bloch phase.
        inverses = (np.linalg.inv(matrix) for matrix in source.matrices)
    for inverse, target_matrix in zip(inverses, target.matrices):
        projector += np.kron(inverse.T, target_matrix)
    projector /= len(source.matrices)
    vectors = _image(projector, atol, rtol)
    maps = vectors.T.reshape((-1, source.dimension, target.dimension)).transpose(0, 2, 1)
    residual = 0.0
    for source_matrix, target_matrix in zip(source.matrices, target.matrices):
        residual = max(
            residual, _check_residual(maps @ source_matrix, target_matrix @ maps, atol, rtol)
        )
    return IntertwinerBasis(source, target, _readonly(maps), residual, atol, rtol)


def _validate_tolerances(atol: float, rtol: float) -> None:
    if not np.isfinite(atol) or not np.isfinite(rtol) or atol <= 0 or rtol < 0:
        raise ValueError("atol must be positive and rtol nonnegative, both finite.")


def _image(projector: NDArray[np.float64 | np.complex128], atol: float, rtol: float) -> Matrix:
    _validate_tolerances(atol, rtol)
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
    """Representation whose fixed subspace is spanned by ``vectors``."""

    vectors: Matrix
    """Immutable basis columns of shape ``(representation.dimension, number_of_invariants)``.

    Coordinates use ``representation.basis``. Solver-produced columns are orthonormal
    in the Euclidean coordinate inner product, which need not be the physical metric.
    """

    residual: float
    """Maximum absolute entry of ``representation.matrices[g] @ vectors - vectors`` over ``g``.

    This unnormalized, coordinate-dependent error is zero for an empty basis.
    It is not a relative error.
    """

    atol: float
    """Positive absolute tolerance used for rank selection, trace/rank and invariance checks."""

    rtol: float
    """Nonnegative relative tolerance used for rank selection, trace/rank and invariance checks.

    Invariance is checked entrywise with ``abs(actual - expected) <= atol + rtol * abs(expected)``,
    where ``expected`` is ``vectors``.
    """


@dataclass(frozen=True, eq=False)
class IntertwinerBasis:
    """Independent maps with shape ``(number_of_maps, target_dim, source_dim)``."""

    source: GammaRepresentation | LittleGroupRepresentation
    """Domain representation of the maps, defining their input coordinates."""

    target: GammaRepresentation | LittleGroupRepresentation
    """Codomain representation, sharing the source's context and real or complex scalar type."""

    maps: Matrix
    """Immutable independent maps of shape ``(number_of_maps, target.dimension, source.dimension)``.

    Each map sends source coordinate columns to target coordinate columns and satisfies
    ``A @ source.matrices[g] == target.matrices[g] @ A`` within the stored tolerances.
    """

    residual: float
    """Maximum absolute entry of ``A @ source.matrices[g] - target.matrices[g] @ A`` over all maps and ``g``.

    This unnormalized, coordinate-dependent error is zero for an empty basis.
    It is not a relative error.
    """

    atol: float
    """Positive absolute tolerance used for rank selection, trace/rank and equivariance checks."""

    rtol: float
    """Nonnegative relative tolerance used for rank selection, trace/rank and equivariance checks.

    Equivariance is checked entrywise with ``abs(actual - expected) <= atol + rtol * abs(expected)``,
    where ``expected`` is ``target.matrices[g] @ A``.
    """

    def monomial_coefficients(self) -> Matrix:
        """Convert maps from a symmetric power to ordinary monomial coefficients.

        The last axis follows ``source.basis.exponents``. Nested powers are
        polynomials in the immediate base coordinates, not in the original vector.
        """
        if not isinstance(self.source.basis, SymmetricPowerBasis):
            raise TypeError("Monomial conversion requires a symmetric-power source.")
        return self.maps * self.source.basis.scales

    def to_latex(
        self,
        variables: Sequence[str] | None = None,
        *,
        algebraic: bool = True,
        atol: float = 1e-12,
    ) -> list[str]:
        """Return one LaTeX expression per basis map (a column for vector outputs).

        Install ``spgrep[latex]`` to use this method. Variable names default to
        x_1, x_2, ... . A symmetric power uses its immediate base coordinates.
        A tensor product takes all left coordinates followed by all right coordinates.

        Real and imaginary parts within absolute tolerance of zero are omitted.
        With ``algebraic=True``, small rational and algebraic numbers of degree up
        to three are recognized numerically within the same tolerance. Other
        coefficients are printed as decimals. Set ``algebraic=False, atol=0``
        to display the floating-point coefficients. The stored maps are unchanged.
        """
        try:
            from spgrep.symmetry._polynomial_latex import render_maps
        except ModuleNotFoundError as exc:
            if exc.name in ("sympy", "mpmath"):
                raise ImportError("Install spgrep[latex] to render polynomial maps.") from exc
            raise

        return render_maps(self, variables, algebraic=algebraic, atol=atol)

    def evaluate(self, components: ArrayLike, right: ArrayLike | None = None) -> Matrix:
        """Evaluate the maps, returning shape ``(number_of_maps, target_dim)``.

        A symmetric power takes one vector in its base. A tensor product takes
        two vectors in its factor bases. For ``strain @ M.sym(2)``, pass six
        strain components and ``M.sym(2).basis.evaluate(m)`` for magnetization.
        """
        basis = self.source.basis
        if isinstance(basis, TensorProductBasis):
            if right is None:
                raise TypeError("Tensor-product evaluation requires both factor vectors.")
            return self.maps @ basis.evaluate(components, right)
        if not isinstance(basis, SymmetricPowerBasis):
            raise TypeError(
                "Polynomial evaluation requires a symmetric-power or tensor-product source."
            )
        if right is not None:
            raise TypeError("Symmetric-power evaluation takes one vector in its base.")
        return self.maps @ basis.evaluate(components)
