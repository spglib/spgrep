"""Independent tensor and polynomial checks, including nonorthogonal coordinates."""

from dataclasses import replace
from itertools import product

import numpy as np
import pytest
import sympy as sp

from spgrep.symmetry.context import CrystalFrame, SpaceGroupContext
from spgrep.symmetry.polynomial import CoordinateBasis, GammaRepresentation, SymmetricPowerBasis


@pytest.fixture
def cyclic_context():
    r = np.array([[0, -1, 0], [1, 0, 0], [0, 0, 1]])
    # Identity is deliberately not first.
    rotations = [np.linalg.matrix_power(r, i) for i in (1, 2, 0, 3)]
    return SpaceGroupContext.from_primitive_symmetry(
        CrystalFrame.from_lattice(np.eye(3)), rotations, np.zeros((4, 3))
    )


@pytest.fixture
def oblique_context():
    r = np.array([[0, -1, 0], [1, -1, 0], [0, 0, 1]])
    return SpaceGroupContext.from_primitive_symmetry(
        CrystalFrame.from_lattice([[1, 0, 0], [-0.5, np.sqrt(3) / 2, 0], [0, 0, 2]]),
        [r, r @ r, np.eye(3)],
        np.zeros((3, 3)),
    )


def tensor_embedding(dimension, degree):
    """Full-tensor oracle without using the polynomial implementation's layout."""
    words = list(product(range(dimension), repeat=degree))
    exponents = sorted(
        {tuple(word.count(i) for i in range(dimension)) for word in words}, reverse=True
    )
    embedding = np.zeros((dimension**degree, len(exponents)))
    for column, exponent in enumerate(exponents):
        indices = [
            i
            for i, word in enumerate(words)
            if tuple(word.count(j) for j in range(dimension)) == exponent
        ]
        embedding[indices, column] = 1 / np.sqrt(len(indices))
    return embedding


def assert_in_span(columns, vector):
    fitted = columns @ np.linalg.lstsq(columns, vector, rcond=None)[0]
    np.testing.assert_allclose(fitted, vector, atol=1e-10)


@pytest.mark.parametrize("degree", [0, 1, 2, 3])
@pytest.mark.parametrize("complex_scalars", [False, True])
def test_compressed_action_against_full_tensor(cyclic_context, degree, complex_scalars):
    change = np.array([[1, 0.4], [0.2, 1.7]], dtype=complex if complex_scalars else float)
    if complex_scalars:
        change[0, 1] += 0.3j
    matrices = change @ cyclic_context.rotations[:, :2, :2] @ np.linalg.inv(change)
    rep = GammaRepresentation(cyclic_context, matrices)
    power = rep.sym(degree)
    embedding = tensor_embedding(2, degree)
    point = np.array([0.3, -0.8])
    if complex_scalars:
        point = point + [0.1j, -0.4j]
    for matrix, compressed in zip(matrices, power.matrices):
        full = np.ones((1, 1))
        for _ in range(degree):
            full = np.kron(full, matrix)
        np.testing.assert_allclose(compressed, embedding.T @ full @ embedding, atol=1e-12)
        np.testing.assert_allclose(
            power.basis.evaluate(matrix @ point),
            compressed @ power.basis.evaluate(point),
            atol=1e-12,
        )


def test_normalization_and_nested_variables(cyclic_context):
    basis = SymmetricPowerBasis(CoordinateBasis(2), 2)
    assert basis.exponents == ((2, 0), (1, 1), (0, 2))
    np.testing.assert_allclose(basis.evaluate([2, 3]), [4, 6 * np.sqrt(2), 9])
    strain = GammaRepresentation.polar_vector(cyclic_context).sym(2)
    quadratic_strain = strain.sym(2)
    assert strain.dimension == 6
    assert quadratic_strain.dimension == 21
    assert quadratic_strain.basis.base is strain.basis
    # These are independent strain components, not a rank-one vector tensor.
    point = np.array([1, 0, 0, 2, 0, 3])
    tensor = np.kron(point, point)
    np.testing.assert_allclose(
        quadratic_strain.basis.evaluate(point), tensor_embedding(6, 2).T @ tensor
    )
    assert SymmetricPowerBasis(strain.basis, 8).dimension == 1287


def test_latex_reciprocal_quadratic(oblique_context):
    # The two-dimensional basal representation has a unique invariant quadratic.
    reciprocal = GammaRepresentation.reciprocal_vector(oblique_context, coordinates="fractional")
    basal = GammaRepresentation(oblique_context, reciprocal.matrices[:, :2, :2])
    result = basal.sym(2).intertwiner_basis(GammaRepresentation.trivial(oblique_context))
    x, y = sp.symbols("x y")
    sign = np.sign(result.evaluate([1, 0]).item())
    expected = int(sign) * sp.sqrt(10) * (x**2 + x * y + y**2) / 5
    assert result.to_latex(["x", "y"]) == [sp.latex(expected)]
    np.testing.assert_allclose(result.evaluate([2, 3]), float(expected.subs({x: 2, y: 3})))
    with pytest.raises(ValueError, match="variable names"):
        result.to_latex(["x", "x"])


def test_latex_algebraic_and_decimal_coefficients(cyclic_context):
    trivial = GammaRepresentation.trivial(cyclic_context, scalar="complex")
    constant = trivial.sym(0).intertwiner_basis(trivial)
    expected = [
        sp.sqrt(2) / 3,
        (1 + sp.sqrt(5)) / 2,
        2 ** sp.Rational(1, 3),
        sp.I * sp.sqrt(3) / 2,
    ]
    for exact in expected:
        numerical = replace(constant, maps=np.array([[[complex(exact)]]]))
        assert numerical.to_latex() == [sp.latex(sp.factor_terms(exact))]
    value = np.pi + 1e-14j
    numerical = replace(constant, maps=np.array([[[value]]]))
    decimal = sp.Float(repr(float(np.pi)), 17)
    assert numerical.to_latex() == [sp.latex(decimal)]
    assert numerical.to_latex(algebraic=False, atol=0) == [
        sp.latex(decimal + sp.I * sp.Float("1e-14", 17))
    ]


def test_latex_vector_and_product_coordinates(cyclic_context):
    vector = GammaRepresentation.polar_vector(cyclic_context)
    scalar = GammaRepresentation.trivial(cyclic_context)
    column = scalar.sym(1).intertwiner_basis(vector)
    coefficient = column.evaluate([1]).item(2)
    assert isinstance(coefficient, float)
    amplitude = round(coefficient)
    assert abs(amplitude) == 1
    assert column.to_latex(["t"]) == [sp.latex(sp.Matrix([0, 0, amplitude * sp.Symbol("t")]))]
    # Independent coordinates of the two factors, with the right index varying fastest.
    bilinear = (scalar @ scalar).intertwiner_basis(scalar)
    coefficient = bilinear.evaluate([1], [1]).item()
    assert isinstance(coefficient, float)
    assert bilinear.to_latex(["u", "v"]) == [
        sp.latex(round(coefficient) * sp.Symbol("u") * sp.Symbol("v"))
    ]
    odd = GammaRepresentation(cyclic_context, cyclic_context.rotations[:, :2, :2])
    assert odd.sym(1).intertwiner_basis(scalar).to_latex() == []


def test_real_intertwiner_multiplicity_and_polynomial_evaluation(cyclic_context):
    vector = GammaRepresentation(cyclic_context, cyclic_context.rotations[:, :2, :2])
    maps = vector.sym(1).intertwiner_basis(vector)
    assert maps.maps.shape == (2, 2, 2)  # Real commutant includes the complex structure.
    columns = maps.maps.reshape(2, -1).T
    assert_in_span(columns, np.eye(2).ravel())
    assert_in_span(columns, np.array([[0, -1], [1, 0]]).ravel())
    cubic = vector.sym(3).intertwiner_basis(vector)
    assert cubic.maps.shape == (4, 2, 4)
    point = np.array([0.3, -0.7])
    for matrix in vector.matrices:
        np.testing.assert_allclose(
            cubic.evaluate(matrix @ point), (matrix @ cubic.evaluate(point).T).T, atol=1e-12
        )
    coefficients = cubic.monomial_coefficients()
    monomials = [point[0] ** 3, point[0] ** 2 * point[1], point[0] * point[1] ** 2, point[1] ** 3]
    np.testing.assert_allclose(coefficients @ monomials, cubic.evaluate(point))
    assert cubic.residual < 1e-12


def test_complex_polynomial_selection(cyclic_context):
    phases = cyclic_context.rotations[:, 0, 0] + 1j * cyclic_context.rotations[:, 1, 0]
    rep = GammaRepresentation(cyclic_context, phases[:, None, None])
    scalar = GammaRepresentation.trivial(cyclic_context, scalar="complex")
    for degree in (0, 1, 2, 3, 4, 5):
        power = rep.sym(degree)
        invariants = power.invariant_basis()
        assert invariants.vectors.shape == (1, int(degree % 4 == 0))
        assert power.intertwiner_basis(scalar).maps.shape == (int(degree % 4 == 0), 1, 1)
        assert power.intertwiner_basis(rep).maps.shape == (int(degree % 4 == 1), 1, 1)


def test_oblique_reciprocal_polynomials(oblique_context):
    reciprocal = GammaRepresentation.reciprocal_vector(oblique_context)
    direct = GammaRepresentation.polar_vector(oblique_context, coordinates="fractional")
    cartesian = GammaRepresentation.reciprocal_vector(oblique_context, coordinates="cartesian")
    assert reciprocal.basis.coordinates == "reciprocal_fractional"
    assert direct.basis.coordinates == "direct_fractional"
    np.testing.assert_allclose(
        reciprocal.matrices, np.linalg.inv(direct.matrices).transpose(0, 2, 1)
    )
    point = np.array([0.31, -0.27, 0.12])
    c = np.linalg.inv(oblique_context.frame.lattice)
    np.testing.assert_allclose(c @ reciprocal.matrices, cartesian.matrices @ c, atol=1e-12)
    power = reciprocal.sym(2)
    maps = power.intertwiner_basis(GammaRepresentation.trivial(oblique_context))
    assert maps.maps.shape == (2, 1, 6)
    # |k_cart|^2 = k_fractional^T G^-1 k_fractional.
    metric_inverse = np.linalg.inv(oblique_context.frame.metric)
    embedding = tensor_embedding(3, 2)
    known_covector = embedding.T @ metric_inverse.ravel()
    assert_in_span(maps.maps[:, 0, :].T, known_covector)
    assert known_covector @ power.basis.evaluate(point) == pytest.approx(
        np.linalg.norm(c @ point) ** 2
    )
    for matrix in reciprocal.matrices:
        np.testing.assert_allclose(maps.evaluate(matrix @ point), maps.evaluate(point), atol=1e-12)
    fixed = power.invariant_basis()
    assert fixed.vectors.shape == (6, 2)
    # In a nonorthogonal basis the metric covector is not itself a fixed tensor.
    assert np.max(np.abs(power.matrices @ known_covector - known_covector)) > 0.1
    assert_in_span(fixed.vectors, embedding.T @ oblique_context.frame.metric.ravel())


def test_axes_change_preserves_polynomial_values(oblique_context):
    old = oblique_context
    p = np.array([[1, 1, 0], [0, 1, 1], [0, 0, 1]])
    new = old.change_basis(p, origin_shift=[0.1, -0.2, 0.3])
    k_old = np.array([0.31, 0.27, -0.12])
    k_new = p.T @ k_old
    old_power = GammaRepresentation.reciprocal_vector(old).sym(2)
    new_power = GammaRepresentation.reciprocal_vector(new).sym(2)
    embedding = tensor_embedding(3, 2)
    basis_change = embedding.T @ np.kron(p.T, p.T) @ embedding
    old_maps = old_power.intertwiner_basis(GammaRepresentation.trivial(old))
    new_maps = new_power.intertwiner_basis(GammaRepresentation.trivial(new))
    transported = old_maps.maps[:, 0, :] @ np.linalg.inv(basis_change)
    for row in transported:
        assert_in_span(new_maps.maps[:, 0, :].T, row)
    np.testing.assert_allclose(
        transported @ new_power.basis.evaluate(k_new), old_maps.evaluate(k_old)[:, 0]
    )


def test_constructor_and_scalar_contracts(cyclic_context):
    matrices = cyclic_context.rotations.astype(float)
    rep = GammaRepresentation(cyclic_context, matrices)
    matrices[:] = 0
    np.testing.assert_allclose(rep.matrices, cyclic_context.rotations)
    for array in (rep.matrices, rep.sym(2).basis.scales, rep.invariant_basis().vectors):
        with pytest.raises(ValueError):
            array.setflags(write=True)
    with pytest.raises(ValueError, match="same space-group context"):
        rep.intertwiner_basis(
            GammaRepresentation.polar_vector(cyclic_context.change_basis(np.eye(3)))
        )
    with pytest.raises(ValueError, match="complexify"):
        rep.intertwiner_basis(rep.complexify())
    assert rep.complexify().intertwiner_basis(rep.complexify()).maps.shape == (3, 3, 3)
    for matrices in (np.zeros((4, 2, 2)), np.ones((4, 0, 0)), np.full((4, 2, 2), np.nan)):
        with pytest.raises(ValueError):
            GammaRepresentation(cyclic_context, matrices)
    for degree in (-1, True):
        with pytest.raises(ValueError):
            rep.sym(degree)
    with pytest.raises(TypeError):
        rep.sym(1.5)  # ty: ignore[invalid-argument-type]
    for atol, rtol in ((0, 1e-7), (1e-8, -1), (np.nan, 0)):
        with pytest.raises(ValueError):
            rep.invariant_basis(atol=atol, rtol=rtol)
    with pytest.raises(ValueError, match="base coordinates"):
        rep.sym(2).basis.evaluate([1, 2])


def test_nonzero_k_glide_representation_is_rejected():
    group = SpaceGroupContext.from_primitive_symmetry(
        CrystalFrame.from_lattice(np.eye(3)),
        [np.eye(3), np.diag([1, -1, 1])],
        [[0, 0, 0], [0.5, 0, 0]],
    )
    small_rep = np.where(group.rotations[:, 1, 1] == -1, 1j, 1)
    with pytest.raises(ValueError, match="Gamma quotient"):
        GammaRepresentation(group, small_rep[:, None, None])


def test_gamma_tensor_product_coordinates(oblique_context):
    direct = GammaRepresentation.polar_vector(oblique_context, coordinates="fractional")
    reciprocal = GammaRepresentation.reciprocal_vector(oblique_context)
    plane = GammaRepresentation(oblique_context, reciprocal.matrices[:, :2, :2])
    product = direct @ plane
    assert product.basis.left is direct.basis
    assert product.basis.right is plane.basis
    x, y = [1, 2, 3], [4, 5]
    coords = product.basis.evaluate(x, y)
    np.testing.assert_array_equal(coords, [4, 5, 8, 10, 12, 15])
    np.testing.assert_array_equal(
        product.basis.evaluate(np.array(x, dtype=np.int8) * 10, np.array(y, dtype=np.int8) * 10),
        100 * coords,
    )
    for action, left, right in zip(product.matrices, direct.matrices, plane.matrices):
        np.testing.assert_allclose(action @ coords, np.outer(left @ x, right @ y).ravel())
    with pytest.raises(ValueError, match="dimension"):
        product.basis.evaluate(y, x)
    with pytest.raises(ValueError, match="finite"):
        product.basis.evaluate([1, np.nan, 3], y)
    with pytest.raises(ValueError, match="same space-group context"):
        _ = direct @ GammaRepresentation.trivial(oblique_context.change_basis(np.eye(3)))
    with pytest.raises(ValueError, match="complexify"):
        _ = direct @ plane.complexify()


def test_complex_gamma_tensor_product(cyclic_context):
    phases = cyclic_context.rotations[:, 0, 0] + 1j * cyclic_context.rotations[:, 1, 0]
    left = GammaRepresentation(cyclic_context, phases[:, None, None])
    right = GammaRepresentation(cyclic_context, phases.conj()[:, None, None])
    scalar = GammaRepresentation.trivial(cyclic_context, scalar="complex")
    maps = (left @ right).intertwiner_basis(scalar)
    assert maps.maps.shape == (1, 1, 1)
    np.testing.assert_allclose(maps.evaluate([1j], [1j]), -maps.evaluate([1], [1]))
    assert (left @ left).intertwiner_basis(scalar).evaluate([1j], [1j]).shape == (0, 1)
    with pytest.raises(TypeError, match="both factor vectors"):
        maps.evaluate([1j])


def test_subspace_preserves_complex_basis(cyclic_context):
    vector = GammaRepresentation.polar_vector(cyclic_context).complexify()
    # The two circular polarizations are independent invariant lines. Mix and
    # rescale them to give a nonorthogonal basis of their common plane.
    b = np.array([[1, 2], [1j, 1], [0, 0]])
    restricted = vector.restrict_to_subspace(b)
    assert restricted.parent is vector
    assert restricted.representation.context is cyclic_context
    for matrix, action in zip(vector.matrices, restricted.representation.matrices):
        np.testing.assert_allclose(
            action, np.linalg.solve(b[:2], matrix[:2, :2] @ b[:2]), atol=1e-12
        )
    assert restricted.representation.sym(2).invariant_basis().vectors.shape == (3, 1)
    assert restricted.invariant_basis().vectors.shape == (2, 0)
    b[:] = 0
    assert np.linalg.matrix_rank(restricted.embedding) == 2
    with pytest.raises(ValueError):
        restricted.embedding.setflags(write=True)


def test_subspace_validation(cyclic_context):
    vector = GammaRepresentation.polar_vector(cyclic_context)
    for b in (np.eye(2), np.ones((3, 0)), np.ones((3, 4)), np.array([1, 2, 3])):
        with pytest.raises(ValueError, match="shape"):
            vector.restrict_to_subspace(b)
    with pytest.raises(ValueError, match="finite"):
        vector.restrict_to_subspace([[0], [0], [np.nan]])
    with pytest.raises(ValueError, match="full column rank"):
        vector.restrict_to_subspace([[1, 2], [0, 0], [1, 2]])
    with pytest.raises(ValueError, match="complexify"):
        vector.restrict_to_subspace([[1], [1j], [0]])
    for scale in (1, 1e-20):
        with pytest.raises(ValueError, match="not invariant"):
            vector.restrict_to_subspace(scale * np.array([[1], [0], [0]]))
        restricted = vector.restrict_to_subspace(scale * np.array([[0], [0], [1]]))
        np.testing.assert_allclose(restricted.representation.matrices, 1)
