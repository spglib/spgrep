"""Translation and glide selection rules on a single star arm."""

import numpy as np
import pytest

from spgrep import get_spacegroup_irreps_from_primitive_symmetry
from spgrep.symmetry.context import CrystalFrame, SpaceGroupContext, WaveVector
from spgrep.symmetry.polynomial import GammaRepresentation, LittleGroupRepresentation


@pytest.fixture
def glide():
    return SpaceGroupContext.from_primitive_symmetry(
        CrystalFrame.from_lattice(np.eye(3)),
        [np.diag([1, -1, 1]), np.eye(3)],
        [[0.5, 0, 0], [0, 0, 0]],
    )


def test_boundary_glide_from_spgrep(glide):
    k = WaveVector.from_fractional(glide, [0.5, 0, 0])
    irreps, mapping = get_spacegroup_irreps_from_primitive_symmetry(
        glide.rotations, glide.translations, k.fractional
    )
    assert len(irreps) == 2
    for irrep in irreps:
        rep = LittleGroupRepresentation(k, irrep[::-1], mapping_little_group=mapping[::-1])
        scalar = rep.sym(0)
        assert np.array_equal(rep.mapping_little_group, mapping)
        np.testing.assert_allclose(rep.matrices, irrep)
        for degree, count in [(1, 0), (2, 0), (4, 1)]:
            power = rep.sym(degree)
            assert power.sector.is_equivalent(scalar.sector) == (degree % 2 == 0)
            result = power.intertwiner_basis(scalar)
            assert result.maps.shape == (count, 1, 1)
            assert result.residual < 1e-12
            if count:
                point = np.array([1 + 2j])
                np.testing.assert_allclose(result.evaluate(point), result.maps[:, :, 0] * point**4)
                for matrix in rep.matrices:
                    np.testing.assert_allclose(
                        result.evaluate(matrix @ point), result.evaluate(point)
                    )
        assert rep.sym(5).intertwiner_basis(rep).maps.shape == (1, 1, 1)


def test_fractional_translation_selection_keeps_original_domain(glide):
    # The glide exchanges the two arms; only translations stabilize this arm.
    k = WaveVector.from_fractional(glide, [0, 1 / 3, 0])
    rep = LittleGroupRepresentation(k, [[[1]]], mapping_little_group=[glide.identity_index])
    scalar = rep.sym(0)
    assert rep.sym(2).intertwiner_basis(scalar).maps.shape == (0, 1, 1)
    cubic = rep.sym(3)
    assert cubic.intertwiner_basis(scalar).maps.shape == (1, 1, 1)
    assert len(cubic.sector.mapping_little_group) == 2
    np.testing.assert_array_equal(cubic.mapping_little_group, [glide.identity_index])
    full = LittleGroupRepresentation(
        scalar.sector, np.ones((2, 1, 1)), mapping_little_group=[0, 1]
    )
    with pytest.raises(ValueError, match="domain"):
        cubic.intertwiner_basis(full)
    with pytest.raises(TypeError, match="little-group target"):
        cubic.intertwiner_basis(GammaRepresentation.trivial(glide))  # ty: ignore[invalid-argument-type]
    with pytest.raises(ValueError, match="atol"):
        rep.intertwiner_basis(scalar, atol=-1)


def test_nonzero_identity_translation_and_glide_gauge(glide):
    translations = glide.translations + [1, 0, 0]
    shifted = SpaceGroupContext.from_primitive_symmetry(glide.frame, glide.rotations, translations)
    k = WaveVector.from_fractional(shifted, [0.5, 0, 0])
    matrices = np.array([[[-1j]], [[-1]]])
    rep = LittleGroupRepresentation(k, matrices, mapping_little_group=[0, 1])
    assert rep.sym(4).intertwiner_basis(rep.sym(0)).maps.shape == (1, 1, 1)
    matrices[shifted.identity_index] = 1
    with pytest.raises(ValueError, match="Identity"):
        LittleGroupRepresentation(k, matrices, mapping_little_group=[0, 1])


def test_invalid_imports(glide):
    k = WaveVector.from_fractional(glide, [0.5, 0, 0])
    for mapping in ([0, 0], [0], [1, 2], [0.0, 1.0]):
        with pytest.raises(ValueError, match="mapping"):
            LittleGroupRepresentation(k, [[[1j]], [[1]]], mapping_little_group=mapping)
    with pytest.raises(ValueError, match="translation-carry"):
        LittleGroupRepresentation(k, [[[1]], [[1]]], mapping_little_group=[0, 1])
    with pytest.raises(ValueError, match="square"):
        LittleGroupRepresentation(k, [1j, 1], mapping_little_group=[0, 1])


def test_intertwiner_between_independent_bloch_bases(glide):
    k = WaveVector.from_fractional(glide, [0.5, 0, 0])
    change = np.array([[1, 1j], [0, 2]])
    # Two glide eigenlines, expressed in nonorthogonal coordinates.
    action = change @ np.diag([1j, -1j]) @ np.linalg.inv(change)
    source = LittleGroupRepresentation(k, [action, np.eye(2)], mapping_little_group=[0, 1])
    target = LittleGroupRepresentation(
        WaveVector.from_fractional(glide, [1.5, 0, 0]),
        [[[1j]], [[1]]],
        mapping_little_group=[0, 1],
    )
    maps = source.sym(1).intertwiner_basis(target)
    assert maps.maps.shape == (1, 1, 2)
    np.testing.assert_allclose(maps.evaluate(change[:, 1]), 0, atol=1e-12)
    assert np.linalg.norm(maps.evaluate(change[:, 0])) > 0.1
    assert maps.residual < 1e-12


def test_check_multiplier_even_for_numerically_equivalent_sectors(glide):
    translations = glide.translations.copy()
    translations[glide.rotations[:, 1, 1] == -1] += [100, 0, 0]
    group = SpaceGroupContext.from_primitive_symmetry(glide.frame, glide.rotations, translations)

    def rep(kx):
        k = WaveVector.from_fractional(group, [kx, 0, 0])
        phases = np.exp(-2j * np.pi * group.translations[:, 0] * kx)
        return LittleGroupRepresentation(k, phases[:, None, None], mapping_little_group=[0, 1])

    left, right = rep(0.5), rep(0.5 + group.atol / 2)
    assert left.sector.is_equivalent(right.sector)
    with pytest.raises(ValueError, match="multipliers do not cancel"):
        left.intertwiner_basis(right)
