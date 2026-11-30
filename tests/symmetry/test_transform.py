import numpy as np
import pytest

from spgrep._moyo import search_symmetry
from spgrep.symmetry.transform import (
    get_centering,
    get_primitive_transformation_matrix,
    transform_symmetry_and_kpoint,
    unique_primitive_symmetry,
)
from spgrep.utils import get_symmetry_from_hall_number


def test_transformation(corundum_cell):
    # T in conventional basis
    kpoint = np.array([0, 1, 1 / 2])
    # R-3c (No. 167) in hexagonal axes, the setting of corundum_cell
    conventional_rotations, conventional_translations, _, _ = search_symmetry(*corundum_cell)
    to_primitive = get_primitive_transformation_matrix(460)
    rotations, translations, primitive_kpoint = transform_symmetry_and_kpoint(
        to_primitive, conventional_rotations, conventional_translations, kpoint
    )
    primitive_rotations, primitive_translations, mapping = unique_primitive_symmetry(
        rotations, translations
    )

    # CDML coefficient
    assert np.allclose(primitive_kpoint, np.array([1 / 2, 1 / 2, -1 / 2]))

    # 12 unique symmetry operations with primitive cell in R-3c.
    assert primitive_rotations.shape == (12, 3, 3)
    assert primitive_translations.shape == (12, 3)
    assert set(mapping) == set(range(12))

    assert np.allclose([np.abs(np.linalg.det(r)) for r in primitive_rotations], 1)


@pytest.mark.parametrize(
    "hall_symbol,expect",
    [
        ("-P 2c 2b", "P"),
        ("R -3c", "R"),
    ],
)
def test_get_centering(hall_symbol, expect):
    assert get_centering(hall_symbol) == expect


def test_primitive_transformation_matrix_for_all_hall_numbers():
    for hall_number in range(1, 531):
        rotations, translations = get_symmetry_from_hall_number(hall_number)
        to_primitive = get_primitive_transformation_matrix(hall_number)

        # Rotations are integer matrices in a basis of the lattice
        transformed = np.linalg.inv(to_primitive) @ rotations @ to_primitive
        assert np.allclose(transformed, np.around(transformed))

        # Every operation of the primitive cell appears once per centering translation
        primitive_rotations, _, _ = unique_primitive_symmetry(
            *transform_symmetry_and_kpoint(to_primitive, rotations, translations, np.zeros(3))[:2]
        )
        num_centerings = np.around(1 / np.linalg.det(to_primitive))
        assert len(rotations) == num_centerings * len(primitive_rotations)
