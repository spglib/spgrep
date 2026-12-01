"""Coordinate and space-group contracts, checked against explicit physical examples."""

import numpy as np
import pytest

from spgrep.symmetry.context import CrystalFrame, SpaceGroupContext, WaveVector


@pytest.fixture
def hexagonal_context():
    lattice = [[1, 0, 0], [-0.5, np.sqrt(3) / 2, 0], [0, 0, 2]]
    rotation = np.array([[0, -1, 0], [1, -1, 0], [0, 0, 1]])
    # Deliberately put the identity in the middle.
    rotations = np.array([rotation, np.eye(3, dtype=int), rotation @ rotation])
    return SpaceGroupContext.from_primitive_symmetry(
        CrystalFrame.from_lattice(lattice), rotations, np.zeros((3, 3))
    )


@pytest.fixture
def glide_context():
    return SpaceGroupContext.from_primitive_symmetry(
        CrystalFrame.from_lattice(np.eye(3)),
        [np.eye(3), np.diag([1, -1, 1])],
        [[0, 0, 0], [0.5, 0, 0]],
    )


def test_oblique_coordinates(hexagonal_context):
    frame = hexagonal_context.frame
    x = np.array([0.3, -0.2, 0.7])
    k = np.array([0.1, 0.4, -0.3])
    np.testing.assert_allclose(frame.reciprocal_lattice @ frame.lattice.T, np.eye(3), atol=1e-14)
    np.testing.assert_allclose(
        frame.direct_to_cartesian(x) @ frame.reciprocal_to_cartesian(k), x @ k
    )
    np.testing.assert_allclose(
        frame.reciprocal_to_cartesian(k, angular=True),
        2 * np.pi * frame.reciprocal_to_cartesian(k),
    )
    for rotation, reciprocal_rotation, cartesian_rotation in zip(
        hexagonal_context.rotations,
        hexagonal_context.reciprocal_rotations,
        frame.rotation_to_cartesian(hexagonal_context.rotations),
        strict=True,
    ):
        np.testing.assert_array_equal(rotation.T @ reciprocal_rotation, np.eye(3))
        np.testing.assert_allclose(
            frame.direct_to_cartesian(rotation @ x),
            cartesian_rotation @ frame.direct_to_cartesian(x),
        )
        np.testing.assert_allclose(
            frame.reciprocal_to_cartesian(reciprocal_rotation @ k),
            cartesian_rotation @ frame.reciprocal_to_cartesian(k),
            atol=1e-14,
        )
        np.testing.assert_allclose(rotation.T @ frame.metric @ rotation, frame.metric, atol=1e-14)
        np.testing.assert_allclose(
            reciprocal_rotation.T @ np.linalg.inv(frame.metric) @ reciprocal_rotation,
            np.linalg.inv(frame.metric),
            atol=1e-14,
        )


def test_group_order_and_product(hexagonal_context):
    group = hexagonal_context
    assert group.order == 3
    np.testing.assert_array_equal(group.rotations[group.identity_index], np.eye(3))
    for i, ri in enumerate(group.rotations):
        for j, rj in enumerate(group.rotations):
            np.testing.assert_array_equal(group.rotations[group.product_table[i, j]], ri @ rj)


def test_glide_translation_carries_and_small_multiplier(glide_context):
    group = glide_context
    glide = next(i for i, r in enumerate(group.rotations) if r[1, 1] == -1)
    np.testing.assert_array_equal(group.translation_carries[glide, glide], [1, 0, 0])
    k = WaveVector.from_fractional(group, [0.5, 0, 0])
    assert k.translation_phase([1, 0, 0]) == pytest.approx(-1)
    np.testing.assert_array_equal(k.mapping_little_group, np.arange(group.order))
    matrices = np.where(group.rotations[:, 1, 1] == -1, 1j, 1)
    for i in range(group.order):
        for j in range(group.order):
            assert matrices[i] * matrices[j] == pytest.approx(
                k.factor_system[i, j] * matrices[group.product_table[i, j]]
            )


def test_axes_origin_and_representative_changes(glide_context):
    group = glide_context
    p = np.array([[1, 1, 0], [0, 1, 1], [0, 0, 1]])
    origin = np.array([0.1, 0.2, -0.1])
    transformed = group.change_basis(p, origin_shift=origin)
    np.testing.assert_allclose(transformed.frame.origin, origin)
    xnew = np.array([0.2, -0.4, 0.7])
    xold = p @ xnew + origin
    for r, t, rn, tn in zip(
        group.rotations, group.translations, transformed.rotations, transformed.translations
    ):
        np.testing.assert_allclose(r @ xold + t, p @ (rn @ xnew + tn) + origin)
    np.testing.assert_array_equal(transformed.product_table, group.product_table)
    np.testing.assert_allclose(
        transformed.translation_carries, group.translation_carries @ np.linalg.inv(p).T
    )
    k = np.array([0.5, 0, 0])
    np.testing.assert_allclose(
        WaveVector.from_fractional(group, k).factor_system,
        WaveVector.from_fractional(transformed, p.T @ k).factor_system,
    )
    translations = group.translations.copy()
    glide = next(i for i, r in enumerate(group.rotations) if r[1, 1] == -1)
    translations[glide] += [1, 0, 0]
    shifted = SpaceGroupContext.from_primitive_symmetry(group.frame, group.rotations, translations)
    np.testing.assert_allclose(shifted.translations[glide], [1.5, 0, 0])
    np.testing.assert_array_equal(shifted.translation_carries[glide, glide], [3, 0, 0])


def test_labels_preserve_reciprocal_representative(hexagonal_context):
    group = hexagonal_context
    k = WaveVector.from_fractional(group, [1.13, -0.73, 0.1])
    equivalent = WaveVector.from_fractional(group, [0.13, 0.27, 0.1])
    assert k.is_equivalent(equivalent)
    np.testing.assert_array_equal(k.fractional, [1.13, -0.73, 0.1])
    np.testing.assert_array_equal(k.mapping_little_group, [group.identity_index])
    x = np.array([0.2, 0.3, 0.1])
    for rotation, image in zip(group.rotations, k.operation_images):
        assert image @ (rotation @ x) == pytest.approx(k.fractional @ x)
    with pytest.raises(ValueError, match="same space-group context"):
        k.is_equivalent(WaveVector.from_fractional(group.change_basis(np.eye(3)), k.fractional))
    with pytest.raises(ValueError, match="integer primitive"):
        k.translation_phase([0.5, 0.5, 0])


def test_inputs_are_copied_and_immutable():
    lattice = np.eye(3)
    frame = CrystalFrame.from_lattice(lattice)
    group = SpaceGroupContext.from_primitive_symmetry(frame, [np.eye(3)], [[0, 0, 0]])
    components = np.array([0.3, 0, 0])
    k = WaveVector.from_fractional(group, components)
    lattice[:] = 0
    components[:] = 0
    np.testing.assert_array_equal(frame.lattice, np.eye(3))
    assert k.fractional[0] == 0.3
    for array in (
        frame.lattice,
        frame.origin,
        group.rotations,
        group.translations,
        group.product_table,
        group.translation_carries,
        k.fractional,
    ):
        with pytest.raises(ValueError):
            array.setflags(write=True)


@pytest.mark.parametrize(
    "lattice", [np.zeros((3, 3)), np.ones((2, 3)), np.eye(3) * np.nan, np.eye(3) * 1j]
)
def test_invalid_frame(lattice):
    with pytest.raises(ValueError):
        CrystalFrame.from_lattice(lattice)


def test_invalid_space_groups():
    frame = CrystalFrame.from_lattice(np.eye(3))
    cases = [
        ([], []),
        ([np.eye(3), np.eye(3)], [[0, 0, 0], [0.5, 0.5, 0]]),
        ([np.eye(3) * 0.5], [[0, 0, 0]]),
        ([np.diag([2, 1, 1])], [[0, 0, 0]]),
        ([np.eye(3), [[1, 1, 0], [0, 1, 0], [0, 0, 1]]], np.zeros((2, 3))),
        ([np.eye(3), np.diag([1, -1, 1])], [[0, 0, 0], [0.3, 0, 0]]),
        ([np.eye(3)], [[0, 0]]),
    ]
    for rotations, translations in cases:
        with pytest.raises(ValueError):
            SpaceGroupContext.from_primitive_symmetry(frame, rotations, translations)


def test_basis_change_requires_primitive_lattice(glide_context):
    for p in (np.diag([2, 1, 1]), np.diag([0.5, 1, 1]), np.zeros((3, 3))):
        with pytest.raises(ValueError):
            glide_context.change_basis(p)


@pytest.mark.parametrize("scale", [1e-8, 1.0, 1e8])
def test_metric_validation_is_scale_independent(scale):
    frame = CrystalFrame.from_lattice(scale * np.diag([1, 2, 3]))
    swap = np.array([[0, 1, 0], [1, 0, 0], [0, 0, 1]])
    with pytest.raises(ValueError, match="metric"):
        SpaceGroupContext.from_primitive_symmetry(frame, [np.eye(3), swap], np.zeros((2, 3)))
