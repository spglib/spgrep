"""Crystallographic coordinates and ordered primitive space-group representatives."""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from numpy.typing import ArrayLike, NDArray

from spgrep.symmetry.group import get_cayley_table
from spgrep.utils import NDArrayComplex, NDArrayFloat, NDArrayInt


def _readonly(array: NDArray) -> NDArray:
    """Copy numerical data into an immutable buffer."""
    return np.frombuffer(array.tobytes(), dtype=array.dtype).reshape(array.shape)


def _real_array(value: ArrayLike, name: str) -> NDArrayFloat:
    if np.iscomplexobj(value):
        raise ValueError(f"{name} must be real.")
    array = np.asarray(value, dtype=float)
    if not np.all(np.isfinite(array)):
        raise ValueError(f"{name} must contain finite values.")
    return array


def _vector(value: ArrayLike, name: str) -> NDArrayFloat:
    array = _real_array(value, name)
    if array.shape != (3,):
        raise ValueError(f"{name} must have shape (3,).")
    return array


@dataclass(frozen=True, eq=False)
class CrystalFrame:
    """A direct lattice with row-wise basis vectors and a Cartesian origin.

    Use :meth:`from_lattice` for array-like inputs. Reciprocal basis vectors omit
    the factor of ``2*pi``. Coordinate conversions below act on vectors, not points,
    so they do not add the origin. All stored arrays are immutable copies.
    """

    lattice: NDArrayFloat
    """Immutable array of shape ``(3, 3)`` with direct lattice vectors as Cartesian rows."""

    origin: NDArrayFloat = field(default_factory=lambda: np.zeros(3))
    """Immutable Cartesian position of the fractional origin, shape ``(3,)``."""

    def __post_init__(self) -> None:
        lattice = _real_array(self.lattice, "lattice")
        if lattice.shape != (3, 3) or np.linalg.matrix_rank(lattice) != 3:
            raise ValueError("lattice must be a nonsingular (3, 3) array.")
        object.__setattr__(self, "lattice", _readonly(lattice))
        object.__setattr__(self, "origin", _readonly(_vector(self.origin, "origin")))

    @classmethod
    def from_lattice(cls, lattice: ArrayLike, *, origin: ArrayLike = (0, 0, 0)) -> CrystalFrame:
        """Construct a frame; ``origin`` is a Cartesian position."""
        return cls(_real_array(lattice, "lattice"), _vector(origin, "origin"))

    @property
    def reciprocal_lattice(self) -> NDArrayFloat:
        """Row-wise reciprocal basis without ``2*pi``."""
        return np.linalg.inv(self.lattice).T

    @property
    def metric(self) -> NDArrayFloat:
        """Metric for fractional direct components: ``lattice @ lattice.T``."""
        return self.lattice @ self.lattice.T

    def direct_to_cartesian(self, components: ArrayLike) -> NDArrayFloat:
        """Convert a fractional direct vector to Cartesian coordinates."""
        return _vector(components, "components") @ self.lattice

    def rotation_to_cartesian(self, rotations: ArrayLike) -> NDArrayFloat:
        """Express direct fractional rotations of shape ``(..., 3, 3)`` in Cartesian axes.

        Each matrix acts on column vectors. Only the linear part is transformed.
        """
        matrices = _real_array(rotations, "rotations")
        if matrices.shape[-2:] != (3, 3):
            raise ValueError("rotations must have shape (..., 3, 3).")
        basis = self.lattice.T
        return basis @ matrices @ np.linalg.inv(basis)

    def reciprocal_to_cartesian(
        self, components: ArrayLike, *, angular: bool = False
    ) -> NDArrayFloat:
        """Convert reciprocal components to cycles/length, or radians/length if angular."""
        scale = 2 * np.pi if angular else 1.0
        return scale * (_vector(components, "components") @ self.reciprocal_lattice)

    def reciprocal_from_basis(
        self, components: ArrayLike, reciprocal_lattice: ArrayLike | None = None
    ) -> NDArrayFloat:
        """Express a reciprocal vector in this frame's fractional reciprocal coordinates.

        The input basis has Cartesian rows in cycles per unit length. Omitting it
        means the components already use this frame's reciprocal basis. Components
        are retained without reduction modulo the reciprocal lattice.
        """
        vector = _vector(components, "components")
        if reciprocal_lattice is None:
            return vector
        basis = _real_array(reciprocal_lattice, "reciprocal_lattice")
        if basis.shape != (3, 3):
            raise ValueError("reciprocal_lattice must have shape (3, 3).")
        return (vector @ basis) @ self.lattice.T


@dataclass(frozen=True, eq=False)
class SpaceGroupContext:
    """Ordered representatives of a space group in a primitive lattice basis.

    There must be one representative per distinct rotation. Conventional centered
    cells must be converted to primitive coordinates before construction. This
    constructor validates closure and the physical metric, but does not search for
    symmetry or infer missing centering translations from a structure.

    ``translation_carries[i, j]`` satisfies
    ``g_i g_j = {I | translation_carries[i, j]} g_product_table[i, j]``.
    Translations are retained exactly as supplied, without reduction modulo one.
    Context compatibility uses object identity, not abstract group isomorphism.
    """

    frame: CrystalFrame
    """Primitive direct lattice and origin defining the fractional coordinate system."""

    rotations: NDArrayInt
    """Immutable integer rotations of shape ``(order, 3, 3)``, acting on fractional columns."""

    translations: NDArrayFloat
    """Immutable fractional translations of shape ``(order, 3)``, in rotation order.

    Representative ``i`` acts as ``x -> rotations[i] @ x + translations[i]``.
    Lattice-vector offsets are retained rather than reduced modulo one.
    """

    atol: float = 1e-8
    """Positive absolute tolerance for validation and reciprocal-label comparisons.

    Relative tolerance is zero. Metric preservation is checked after normalizing
    the metric by its Frobenius norm.
    """

    product_table: NDArrayInt = field(init=False, repr=False)
    """Immutable quotient multiplication table of shape ``(order, order)``.

    Entry ``[i, j]`` indexes the representative of ``g_i g_j`` modulo primitive
    lattice translations, with rotation ``rotations[i] @ rotations[j]``.
    """

    translation_carries: NDArrayInt = field(init=False, repr=False)
    """Immutable integer translation offsets of shape ``(order, order, 3)``.

    Entry ``[i, j]`` is ``t_i + R_i @ t_j - t_product_table[i, j]`` in primitive
    fractional coordinates; it records the translation lost in the quotient table.
    """

    identity_index: int = field(init=False)
    """Index of the representative with identity rotation.

    Its translation may be a nonzero primitive lattice vector.
    """

    def __post_init__(self) -> None:
        if not np.isfinite(self.atol) or self.atol <= 0:
            raise ValueError("atol must be finite and positive.")
        rotations = _real_array(self.rotations, "rotations")
        if rotations.ndim != 3 or rotations.shape[1:] != (3, 3) or len(rotations) == 0:
            raise ValueError("rotations must have shape (order, 3, 3) with positive order.")
        if not np.allclose(rotations, np.rint(rotations), atol=self.atol, rtol=0):
            raise ValueError("rotations must be integer matrices in a primitive basis.")
        rotations_int = np.rint(rotations).astype(int)
        determinants = np.linalg.det(rotations_int)
        if not np.allclose(np.abs(determinants), 1, atol=self.atol, rtol=0):
            raise ValueError("rotations must preserve the primitive translation lattice.")
        if len(np.unique(rotations_int.reshape(-1, 9), axis=0)) != len(rotations_int):
            raise ValueError("Use one representative per rotation in a primitive cell.")
        metric = self.frame.metric
        metric /= np.linalg.norm(metric)
        if not np.allclose(
            rotations_int.transpose(0, 2, 1) @ metric @ rotations_int,
            metric,
            atol=self.atol,
            rtol=0,
        ):
            raise ValueError("rotations do not preserve the lattice metric.")
        table = get_cayley_table(rotations_int)
        identity_matches = np.flatnonzero(np.all(rotations_int == np.eye(3), axis=(1, 2)))
        if len(identity_matches) != 1:
            raise ValueError("rotations must contain the identity.")
        translations = _real_array(self.translations, "translations")
        if translations.shape != (len(rotations_int), 3):
            raise ValueError("translations must have shape (order, 3).")
        carries = (
            translations[:, None, :]
            + np.einsum("iab,jb->ija", rotations_int, translations)
            - translations[table]
        )
        if not np.allclose(carries, np.rint(carries), atol=self.atol, rtol=0):
            raise ValueError("representatives do not close modulo primitive lattice translations.")
        object.__setattr__(self, "rotations", _readonly(rotations_int))
        object.__setattr__(self, "translations", _readonly(translations))
        object.__setattr__(self, "product_table", _readonly(table))
        object.__setattr__(self, "translation_carries", _readonly(np.rint(carries).astype(int)))
        object.__setattr__(self, "identity_index", int(identity_matches.item()))

    @classmethod
    def from_primitive_symmetry(
        cls,
        frame: CrystalFrame,
        rotations: ArrayLike,
        translations: ArrayLike,
        *,
        atol: float = 1e-8,
    ) -> SpaceGroupContext:
        """Validate and retain ordered primitive symmetry operations."""
        # Validate before integer conversion in __post_init__.
        return cls(frame, np.asarray(rotations), np.asarray(translations), atol)

    @property
    def order(self) -> int:
        """Number of representatives, not the order of the infinite space group."""
        return len(self.rotations)

    @property
    def inverse_indices(self) -> NDArrayInt:
        """For each representative, index its inverse modulo primitive translations."""
        return np.argmax(self.product_table == self.identity_index, axis=1)

    @property
    def reciprocal_rotations(self) -> NDArrayInt:
        """Integer inverse transposes acting on fractional reciprocal columns in operation order."""
        return self.rotations[self.inverse_indices].transpose(0, 2, 1)

    def change_basis(
        self, transformation: ArrayLike, *, origin_shift: ArrayLike = (0, 0, 0)
    ) -> SpaceGroupContext:
        """Change primitive axes with ``x_old = P @ x_new + origin_shift``.

        ``P`` must be integer and unimodular. Operation order is preserved. This
        does not convert conventional cells or transport representation bases.
        """
        p = _real_array(transformation, "transformation")
        if p.shape != (3, 3) or not np.allclose(p, np.rint(p), atol=self.atol, rtol=0):
            raise ValueError("transformation must be a (3, 3) integer matrix.")
        p = np.rint(p)
        if not np.isclose(abs(np.linalg.det(p)), 1, atol=self.atol, rtol=0):
            raise ValueError("transformation must be unimodular.")
        shift = _vector(origin_shift, "origin_shift")
        pinv = np.linalg.inv(p)
        frame = CrystalFrame.from_lattice(
            p.T @ self.frame.lattice,
            origin=self.frame.origin + self.frame.direct_to_cartesian(shift),
        )
        return SpaceGroupContext.from_primitive_symmetry(
            frame,
            pinv @ self.rotations @ p,
            (self.translations + (self.rotations - np.eye(3)) @ shift) @ pinv.T,
            atol=self.atol,
        )


@dataclass(frozen=True, eq=False)
class WaveVector:
    """A Bloch label in a primitive context's reciprocal basis, without ``2*pi``.

    Coordinates are not wrapped into a Brillouin zone. Equivalent labels need not
    have identical representative matrices without a change of Bloch basis phases.
    """

    context: SpaceGroupContext
    """Ordered primitive space-group context defining the reciprocal basis and operations."""

    fractional: NDArrayFloat
    """Immutable reciprocal components of shape ``(3,)``, without a factor of ``2*pi``.

    The supplied reciprocal representative is retained without wrapping modulo one.
    A lattice translation ``n`` acts with phase ``exp(-2*pi*i*fractional.n)``.
    """

    def __post_init__(self) -> None:
        object.__setattr__(self, "fractional", _readonly(_vector(self.fractional, "fractional")))

    @classmethod
    def from_fractional(cls, context: SpaceGroupContext, components: ArrayLike) -> WaveVector:
        """Construct a label without changing its reciprocal representative."""
        return cls(context, _vector(components, "components"))

    def is_equivalent(self, other: WaveVector) -> bool:
        """Compare labels modulo the primitive reciprocal lattice in the same context."""
        if self.context is not other.context:
            raise ValueError("Wave vectors must share the same space-group context.")
        difference = self.fractional - other.fractional
        return bool(np.allclose(difference, np.rint(difference), atol=self.context.atol, rtol=0))

    def translation_phase(self, translation: ArrayLike) -> complex:
        """Return ``exp(-2*pi*i*k.n)`` for an integer primitive lattice translation."""
        n = _vector(translation, "translation")
        if not np.allclose(n, np.rint(n), atol=self.context.atol, rtol=0):
            raise ValueError("translation must be an integer primitive lattice vector.")
        return complex(np.exp(-2j * np.pi * (self.fractional @ np.rint(n))))

    @property
    def operation_images(self) -> NDArrayFloat:
        """One unreduced image per operation: ``R^{-T} k``; duplicate arms are retained."""
        return self.context.reciprocal_rotations @ self.fractional

    @property
    def mapping_little_group(self) -> NDArrayInt:
        """Indices of representatives preserving this label modulo reciprocal vectors."""
        difference = self.operation_images - self.fractional
        return np.flatnonzero(
            np.all(np.abs(difference - np.rint(difference)) <= self.context.atol, axis=1)
        )

    @property
    def factor_system(self) -> NDArrayComplex:
        """Multiplier of small-representation matrices on ``mapping_little_group``.

        This includes representative translation phases. It is not the multiplier
        of phase-stripped little-co-group matrices.
        """
        indices = self.mapping_little_group
        carries = self.context.translation_carries[np.ix_(indices, indices)]
        return np.exp(-2j * np.pi * (carries @ self.fractional))
