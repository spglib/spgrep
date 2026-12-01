"""Reference polynomial spaces in cubic crystals and on a fourfold screw axis."""

from itertools import combinations_with_replacement

import numpy as np
import pytest

from spgrep import get_spacegroup_irreps_from_primitive_symmetry
from spgrep.symmetry.context import CrystalFrame, SpaceGroupContext, WaveVector
from spgrep.symmetry.polynomial import GammaRepresentation, LittleGroupRepresentation
from spgrep.utils import get_symmetry_from_hall_number


def primitive_context(hall):
    rotations, translations = get_symmetry_from_hall_number(hall)
    return SpaceGroupContext.from_primitive_symmetry(
        CrystalFrame.from_lattice(np.eye(3)), rotations, translations
    )


def assert_polynomial_span(result, dimension, degree, reference):
    # A full-rank evaluation matrix makes sampled values determine every
    # coefficient at this degree. Construct the monomials independently.
    powers = np.array(
        [
            np.bincount(word, minlength=dimension)
            for word in combinations_with_replacement(range(dimension), degree)
        ]
    )
    points = powers / degree
    vandermonde = np.prod(points[:, None, :] ** powers[None, :, :], axis=2)
    assert np.linalg.matrix_rank(vandermonde) == len(powers)
    actual = np.concatenate([result.evaluate(point) for point in points], axis=1).T
    expected = np.concatenate([reference(point) for point in points], axis=1).T
    assert actual.shape == expected.shape
    count = expected.shape[1]
    assert np.linalg.matrix_rank(actual) == np.linalg.matrix_rank(expected) == count
    q, _ = np.linalg.qr(actual)
    r, _ = np.linalg.qr(expected)
    assert np.linalg.norm(q @ q.T.conj() - r @ r.T.conj(), ord=2) < 1e-10


def cubic_elastic_terms(s):
    # Sym²(V) uses xx, sqrt(2) xy, sqrt(2) xz, yy, sqrt(2) yz, zz.
    xx, xy, xz, yy, yz, zz = s
    return np.array(
        [
            [(xx**2 + yy**2 + zz**2) / 2],
            [xx * yy + xx * zz + yy * zz],
            [xy**2 + xz**2 + yz**2],
        ]
    )


def test_cubic_elastic_energy():
    """C11, C12 and C44 span the energy quadratic in the six strain components."""
    group = primitive_context(517)  # Pm-3m
    strain = GammaRepresentation.polar_vector(group).sym(2)
    scalar = GammaRepresentation.trivial(group)
    assert_polynomial_span(strain.sym(2).intertwiner_basis(scalar), 6, 2, cubic_elastic_terms)


def test_cubic_elastic_dimensions():
    """OEIS A003082 counts degree-d scalar invariants of cubic strain, starting at d=0."""
    group = primitive_context(517)  # Pm-3m
    strain = GammaRepresentation.polar_vector(group).sym(2)
    scalar = GammaRepresentation.trivial(group)
    for degree, expected in enumerate([1, 1, 3, 6, 11, 18]):
        assert len(strain.sym(degree).intertwiner_basis(scalar).maps) == expected, degree


@pytest.mark.parametrize(
    ("hall", "dimensions"),
    [
        # Inversion kills even degrees. Degree 2m+1 gives OEIS A002620(m+2).
        pytest.param(517, [0, 1, 0, 2, 0, 4, 0, 6, 0, 9], id="Pm-3m"),
        # Degree d >= 1 gives OEIS A008642(d-1).
        pytest.param(511, [0, 1, 1, 2, 2, 4, 4, 6, 6, 9], id="P-43m"),
    ],
)
def test_polar_vector_equivariant_dimensions(hall, dimensions):
    vector = GammaRepresentation.polar_vector(primitive_context(hall))
    for degree, expected in enumerate(dimensions):
        assert len(vector.sym(degree).intertwiner_basis(vector).maps) == expected, degree


def test_cubic_polar_vector():
    vector = GammaRepresentation.polar_vector(primitive_context(517))
    assert_polynomial_span(
        vector.sym(3).intertwiner_basis(vector), 3, 3, lambda x: np.array([x**3, (x @ x) * x])
    )


def test_tetrahedral_quadratic_polar_vector():
    """Zinc-blende susceptibility in cubic axes, d14 = d25 = d36 (doi:10.1038/s41524-022-00930-4)."""
    vector = GammaRepresentation.polar_vector(primitive_context(511))  # P-43m
    assert_polynomial_span(
        vector.sym(2).intertwiner_basis(vector),
        3,
        2,
        lambda x: np.array([[x[1] * x[2], x[2] * x[0], x[0] * x[1]]]),
    )


def test_inversion_forbids_quadratic_polar_vector():
    vector = GammaRepresentation.polar_vector(primitive_context(517))
    assert vector.sym(2).intertwiner_basis(vector).maps.shape == (0, 3, 6)


def test_screw_axis_scalar_at_z():
    """The screw eigenvalue obeys lambda**4 = -1, so has order eight."""
    screw = primitive_context(350)  # P4_1 at Z, (4_1)^4 is one primitive c translation.
    k = WaveVector.from_fractional(screw, [0, 0, 0.5])
    irreps, mapping = get_spacegroup_irreps_from_primitive_symmetry(
        screw.rotations, screw.translations, k.fractional
    )
    assert len(irreps) == 4
    for matrices in irreps:
        q = LittleGroupRepresentation(k, matrices, mapping_little_group=mapping)
        assert q.dimension == 1
        scalar = q.sym(0)
        for degree in range(1, 9):
            result = q.sym(degree).intertwiner_basis(scalar)
            assert result.maps.shape == (int(degree == 8), 1, 1)
            if degree == 8:
                z = 1 + 2j
                coefficient = result.evaluate([1])
                np.testing.assert_allclose(np.abs(coefficient), 1)
                np.testing.assert_allclose(result.evaluate([z]), coefficient * z**8)
