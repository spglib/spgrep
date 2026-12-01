"""Reference polynomial spaces in cubic and hexagonal crystals and on a fourfold screw axis."""

from itertools import combinations_with_replacement
from math import factorial, prod

import numpy as np
import pytest

from spgrep import get_spacegroup_irreps_from_primitive_symmetry
from spgrep.symmetry.context import CrystalFrame, SpaceGroupContext, WaveVector
from spgrep.symmetry.polynomial import GammaRepresentation, LittleGroupRepresentation
from spgrep.utils import get_symmetry_from_hall_number


def primitive_context(hall, lattice=None):
    rotations, translations = get_symmetry_from_hall_number(hall)
    return SpaceGroupContext.from_primitive_symmetry(
        CrystalFrame.from_lattice(np.eye(3) if lattice is None else lattice),
        rotations,
        translations,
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


def test_cubic_magnetoelastic_energy():
    """Energies linear in general strain and quadratic in unconstrained axial magnetization."""
    group = primitive_context(517)  # Pm-3m
    polar = GammaRepresentation.polar_vector(group)
    strain = polar.sym(2)
    axial = GammaRepresentation(
        group, np.linalg.det(polar.matrices)[:, None, None] * polar.matrices
    )
    magnetic_pairs = axial.sym(2)
    energy = (strain @ magnetic_pairs).intertwiner_basis(GammaRepresentation.trivial(group))
    assert energy.maps.shape == (3, 1, 36)

    # The six directions determine every magnetic quadratic by polarization.
    directions = [[1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 1, 0], [1, 0, 1], [0, 1, 1]]
    actual, expected = [], []
    for s in np.eye(6):
        xx, xy, xz, yy, yz, zz = s
        for m in directions:
            x, y, z = m
            diagonal = xx * x * x + yy * y * y + zz * z * z
            cross = (xx + yy + zz) * (x * x + y * y + z * z) - diagonal
            shear = (xy * x * y + xz * x * z + yz * y * z) / np.sqrt(2)
            expected.append([diagonal, cross, shear])
            actual.append(energy.evaluate(s, magnetic_pairs.basis.evaluate(m))[:, 0])
    assert np.linalg.matrix_rank(actual) == np.linalg.matrix_rank(expected) == 3
    assert np.linalg.matrix_rank(np.column_stack((actual, expected)), tol=1e-10) == 3

    s, m = np.arange(1, 7), np.array([2, -3, 1])
    values = energy.evaluate(s, magnetic_pairs.basis.evaluate(m))
    np.testing.assert_allclose(energy.evaluate(s, magnetic_pairs.basis.evaluate(-m)), values)
    for strain_action, axial_action in zip(strain.matrices, axial.matrices):
        transformed = energy.evaluate(
            strain_action @ s, magnetic_pairs.basis.evaluate(axial_action @ m)
        )
        np.testing.assert_allclose(transformed, values, atol=1e-10)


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


def test_hexagonal_elastic_dimensions(hexagonal_lattice):
    """Coefficients of the Molien series for D6h acting on symmetric strain."""
    # Inversion fixes strain. Among the 12 proper rotations, the identity,
    # seven half-turns, two third-turns and two sixth-turns contribute
    # 1 / det(I - t Sym²(R)) with those multiplicities to the group average.
    group = primitive_context(485, hexagonal_lattice)  # P6/mmm
    strain = GammaRepresentation.polar_vector(group).sym(2)
    scalar = GammaRepresentation.trivial(group)
    for degree, expected in enumerate([1, 2, 5, 10, 19, 33]):
        assert len(strain.sym(degree).intertwiner_basis(scalar).maps) == expected, degree


def test_hexagonal_scalar_dimensions(hexagonal_lattice):
    """The generators x²+y², z² and Re((x+iy)⁶) have degrees 2, 2 and 6 in Cartesian axes."""
    group = primitive_context(485, hexagonal_lattice)  # P6/mmm
    vector = GammaRepresentation.polar_vector(group)
    scalar = GammaRepresentation.trivial(group)
    # At degree 2m the dimension is OEIS A001840(m+1). Inversion excludes odd degrees.
    for degree, expected in enumerate([1, 0, 2, 0, 3, 0, 5, 0, 7, 0, 9, 0, 12]):
        assert len(vector.sym(degree).intertwiner_basis(scalar).maps) == expected, degree


@pytest.mark.parametrize(
    ("hall", "extra_constants"),
    [pytest.param(462, ("116", "145"), id="P6"), pytest.param(485, (), id="P6/mmm")],
)
def test_hexagonal_third_order_elastic_constants(hexagonal_lattice, hall, extra_constants):
    """Telyatnik, Appendix A.9 and A.10 (doi:10.1107/S2053273324007666)."""
    group = primitive_context(hall, hexagonal_lattice)
    strain = GammaRepresentation.polar_vector(group).sym(2)
    cubic = strain.sym(3)
    energy = cubic.intertwiner_basis(GammaRepresentation.trivial(group))

    # Voigt strain is (xx, yy, zz, 2yz, 2xz, 2xy). Differentiate each cubic
    # energy with respect to these variables to recover its elastic constants.
    voigt_labels = "165243"  # Sym²(V) order: xx, xy, xz, yy, yz, zz
    constants = {}
    for powers, coefficient in zip(cubic.basis.exponents, energy.monomial_coefficients()[:, 0].T):
        indices = "".join(label * power for label, power in zip(voigt_labels, powers))
        shears = sum(indices.count(label) for label in "456")
        constants["".join(sorted(indices))] = (
            coefficient * prod(factorial(p) for p in powers) / np.sqrt(2) ** shears
        )

    independent = ("111", "112", "113", "122", "123", "133", "144", "155", "333", "344")
    independent += extra_constants
    assert len(energy.maps) == len(independent)
    assert np.linalg.matrix_rank([constants[key] for key in independent], tol=1e-10) == len(
        independent
    )
    np.testing.assert_allclose(
        constants["456"], (constants["155"] - constants["144"]) / 2, atol=1e-10
    )
    if extra_constants:
        np.testing.assert_allclose(constants["666"], -constants["116"], atol=1e-10)
        np.testing.assert_allclose(constants["446"], constants["145"], atol=1e-10)
    else:
        np.testing.assert_allclose([constants["116"], constants["145"]], 0, atol=1e-10)


def test_cubic_nonlinear_piezoelectric_coupling():
    """Jaramillo-Alvarado et al., Table 4, group 30 (432), doi:10.3390/ma16093432."""
    vector = GammaRepresentation.polar_vector(primitive_context(503))  # P432
    strain = vector.sym(2)

    def polarization(s):
        # Each of the six nonzero g components contains one shear. The common
        # conversion factor from Voigt strain is absorbed in the free amplitude.
        xx, xy, xz, yy, yz, zz = s
        return np.array([[(yy - zz) * yz, (zz - xx) * xz, (xx - yy) * xy]])

    assert_polynomial_span(strain.sym(2).intertwiner_basis(vector), 6, 2, polarization)


def test_hexagonal_second_harmonic_generation(hexagonal_lattice):
    """Wu and Xiong, Fig. 5(b), unmagnetized D6 (doi:10.1063/5.0118711)."""
    vector = GammaRepresentation.polar_vector(primitive_context(471, hexagonal_lattice))  # P622

    def polarization(field):
        # The two identical input fields symmetrize the last two indices of beta.
        x, y, z = field
        return np.array([[-y * z, x * z, 0]])

    assert_polynomial_span(vector.sym(2).intertwiner_basis(vector), 3, 2, polarization)


@pytest.mark.parametrize(
    ("hall", "dimensions"),
    [
        # P6/mmm: (2t + t^5) / ((1-t^2)^2 (1-t^6)).
        pytest.param(485, [0, 2, 0, 4, 0, 7, 0, 12, 0, 17], id="P6/mmm"),
        # P6mm: (1 + t + t^5) / ((1-t) (1-t^2) (1-t^6)).
        pytest.param(477, [1, 2, 3, 4, 5, 7, 9, 12, 14, 17], id="P6mm"),
    ],
)
def test_hexagonal_polar_vector_dimensions(hexagonal_lattice, hall, dimensions):
    vector = GammaRepresentation.polar_vector(primitive_context(hall, hexagonal_lattice))
    for degree, expected in enumerate(dimensions):
        assert len(vector.sym(degree).intertwiner_basis(vector).maps) == expected, degree


@pytest.mark.parametrize(
    ("representation", "cross_term"),
    [
        pytest.param(GammaRepresentation.polar_vector, -1, id="direct"),
        pytest.param(GammaRepresentation.reciprocal_vector, 1, id="reciprocal"),
    ],
)
def test_hexagonal_quadratic_forms(hexagonal_lattice, representation, cross_term):
    """The basal-plane metric and the squared axial component span the quadratic invariants."""
    group = primitive_context(485, hexagonal_lattice)
    vector = representation(group, coordinates="fractional")
    scalar = GammaRepresentation.trivial(group)

    def reference(point):
        x, y, z = point
        return np.array([[x**2 + cross_term * x * y + y**2], [z**2]])

    assert_polynomial_span(vector.sym(2).intertwiner_basis(scalar), 3, 2, reference)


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


def test_cubic_x5_landau_polynomials():
    """Kim, Hatch and Stokes, Tables I (L7) and II, doi:10.1103/PhysRevB.33.1774."""
    group = primitive_context(517)  # Pm-3m
    # X5- is the transverse polar displacement at X. For each arm k=e_i/2,
    # take eta_i and xi_i along the sum and difference of the other two axes
    # in cyclic order. The first index labels the arm, the second the displacement.
    transverse = np.zeros((3, 3, 6))
    for i in range(3):
        pair = slice(2 * i, 2 * i + 2)
        transverse[i, (i + 1) % 3, pair] = [1, 1]
        transverse[i, (i + 2) % 3, pair] = [1, -1]
    basis = transverse.reshape(9, 6) / np.sqrt(2)
    # |R| permutes the three X arms; R rotates each polar displacement.
    rotations = GammaRepresentation(
        group, [basis.T @ np.kron(abs(r), r) @ basis for r in group.rotations]
    )
    scalar = GammaRepresentation.trivial(group)

    for degree in (2, 4):
        symmetric = rotations.sym(degree)
        coefficients = symmetric.intertwiner_basis(scalar).monomial_coefficients()[:, 0]
        powers = np.array(symmetric.basis.exponents)
        # A primitive translation along i flips both amplitudes on arm i.
        # Averaging over translations drops monomials of odd degree on any arm.
        # Rotations permute arms, so this projection preserves rotation invariance.
        allowed = np.all(powers.reshape(-1, 3, 2).sum(axis=2) % 2 == 0, axis=1)
        points = powers[allowed] / degree
        monomials = np.prod(points[:, None, :] ** powers[None, allowed, :], axis=2)
        assert np.linalg.matrix_rank(monomials) == len(points)
        actual = monomials @ coefficients[:, allowed].T

        eta, xi = points[:, ::2], points[:, 1::2]
        radius = eta**2 + xi**2
        pair_product = eta * xi
        i2 = radius.sum(axis=1)
        if degree == 2:
            expected = i2[:, None]
        else:
            # I2 squared and the four quartic generators I1, I2, I3, I6.
            expected = np.column_stack(
                (
                    i2**2,
                    (eta**4 + xi**4).sum(axis=1),
                    (pair_product**2).sum(axis=1),
                    (pair_product * np.roll(pair_product, -1, axis=1)).sum(axis=1),
                    (
                        pair_product * (np.roll(radius, -1, axis=1) - np.roll(radius, 1, axis=1))
                    ).sum(axis=1),
                )
            )
        count = expected.shape[1]
        assert np.linalg.matrix_rank(actual, tol=1e-10) == count
        assert np.linalg.matrix_rank(expected, tol=1e-10) == count
        assert np.linalg.matrix_rank(np.column_stack((actual, expected)), tol=1e-10) == count


def test_collinear_tetragonal_piezomagnetic_tensor():
    """Spin-only rotations about n fix its line pointwise. Lattice rotations act on strain."""
    group = primitive_context(349, np.diag([1, 1, 2]))  # P4
    # The finite representatives are pure lattice operations with identity spin action.
    spin = GammaRepresentation(group, np.tile(np.eye(3), (group.order, 1, 1)))
    strain = GammaRepresentation.polar_vector(group).sym(2)
    tensor = spin @ strain  # Cartesian normalized strain basis is self-dual.
    axis = np.array([1, 2, 2]) / 3
    embedding = np.kron(axis[:, None], np.eye(6))
    restricted = tensor.restrict_to_subspace(embedding)
    lifted = restricted.embedding @ restricted.invariant_basis().vectors

    # The only responses are n (epsilon_xx + epsilon_yy) and n epsilon_zz.
    expected = np.kron(axis[:, None], np.array([[1, 0, 0, 1, 0, 0], [0, 0, 0, 0, 0, 1]]).T)
    assert lifted.shape == (18, 2)
    assert np.linalg.matrix_rank(lifted) == 2
    assert np.linalg.matrix_rank(np.column_stack((lifted, expected)), tol=1e-10) == 2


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
