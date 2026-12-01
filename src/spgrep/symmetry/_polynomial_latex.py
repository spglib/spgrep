"""Optional symbolic formatting for numerical intertwiner bases."""

from __future__ import annotations

from collections.abc import Sequence
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import isfinite, prod

import sympy as sp
from mpmath import MPContext

from spgrep.symmetry.polynomial import IntertwinerBasis, SymmetricPowerBasis, TensorProductBasis


def render_maps(
    result: IntertwinerBasis, variables: Sequence[str] | None, *, algebraic: bool, atol: float
) -> list[str]:
    if not isfinite(atol) or atol < 0:
        raise ValueError("atol must be nonnegative and finite.")
    basis = result.source.basis
    if isinstance(basis, SymmetricPowerBasis):
        size = basis.base.dimension
    elif isinstance(basis, TensorProductBasis):
        size = basis.left.dimension + basis.right.dimension
    else:
        size = basis.dimension
    if variables is None:
        variables = [f"x_{i + 1}" for i in range(size)]
    if (
        isinstance(variables, str)
        or len(variables) != size
        or not all(isinstance(name, str) and name.strip() for name in variables)
        or len(set(variables)) != size
    ):
        raise ValueError(f"Supply {size} distinct variable names.")
    symbols = [sp.Symbol(name) for name in variables]
    coefficients = result.maps
    if isinstance(basis, SymmetricPowerBasis):
        coefficients = result.monomial_coefficients()
        monomials = [prod(x**p for x, p in zip(symbols, powers)) for powers in basis.exponents]
    elif isinstance(basis, TensorProductBasis):
        left = basis.left.dimension
        monomials = [x * y for x, y in product(symbols[:left], symbols[left:])]
    else:
        monomials = symbols

    # A private precision context keeps identification independent of user settings.
    ctx = MPContext()
    ctx.dps = 40

    @lru_cache(maxsize=1024)
    def number(value: float):
        if abs(value) <= atol:
            return sp.S.Zero
        if algebraic:
            fraction = Fraction(value).limit_denominator(128)
            if abs(float(fraction) - value) <= atol:
                return sp.Rational(fraction.numerator, fraction.denominator)
            # All nonzero roots of integer polynomials of height <= 128 fall
            # between 1/129 and 129 in magnitude (Cauchy's bound and its reciprocal).
            if 1 / 129 <= abs(value) <= 129:
                relation = ctx.findpoly(ctx.mpf(value), 3, tol=max(atol, 1e-15), maxcoeff=129)
                if relation:
                    polynomial = sp.Poly.from_list(relation, sp.Symbol("t"))
                    for root in polynomial.real_roots():
                        if abs(float(root) - value) <= atol:
                            return root
        return sp.Float(repr(value), 17)

    latex = []
    for matrix in coefficients:
        components = [
            sp.Add(
                *(
                    (number(float(c.real)) + sp.I * number(float(c.imag))) * m
                    for c, m in zip(row, monomials)
                    if c != 0
                )
            )
            for row in matrix
        ]
        if algebraic:
            components = [sp.factor_terms(component) for component in components]
        expression = components[0] if len(components) == 1 else sp.Matrix(components)
        latex.append(sp.latex(expression))
    return latex
