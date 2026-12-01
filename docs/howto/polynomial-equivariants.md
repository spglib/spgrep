# Generate polynomial equivariants at Gamma

Use this guide to calculate homogeneous polynomials that transform as a chosen
output representation. The input and output actions must have trivial primitive
lattice translations. The Gamma API supports real or complex linear actions.
For complex polynomials on a single nonzero Bloch sector, use
[`LittleGroupRepresentation`](../api/api_symmetry.md#spgrep.symmetry.polynomial.LittleGroupRepresentation).

You need ordered symmetry operations in a primitive cell and its row-wise lattice
vectors. If your input uses a conventional cell, follow the
[primitive-symmetry guide](primitive-symmetry.md) first.

## Define the crystallographic context

This example uses a threefold rotation in hexagonal axes. Its fractional rotation
matrix is not orthogonal in the Euclidean coordinate metric.

```python
import numpy as np

from spgrep.symmetry.context import CrystalFrame, SpaceGroupContext
from spgrep.symmetry.polynomial import GammaRepresentation

frame = CrystalFrame.from_lattice(
    [[1, 0, 0], [-0.5, np.sqrt(3) / 2, 0], [0, 0, 2]]
)
rotation = np.array([[0, -1, 0], [1, -1, 0], [0, 0, 1]])
group = SpaceGroupContext.from_primitive_symmetry(
    frame,
    [np.eye(3), rotation, rotation @ rotation],
    np.zeros((3, 3)),
)
```

The context retains the lattice, origin, operation order, and translation carries.
All representations participating in an intertwiner calculation must use the
same context object. Matching dimensions or abstract group names is insufficient.

## Generate reciprocal quadratic invariants

A reciprocal-vector variable transforms by $R^{-\mathsf{T}}$ in fractional
coordinates. It is a continuous polynomial variable: its components are not
wrapped modulo reciprocal lattice vectors. This differs from the `WaveVector`
type, which labels a Bloch translation character.

```python
q = GammaRepresentation.reciprocal_vector(group, coordinates="fractional")
quadratic = q.sym(2)
scalar = GammaRepresentation.trivial(group)
polynomials = quadratic.intertwiner_basis(scalar)

assert quadratic.dimension == 6
assert polynomials.maps.shape == (2, 1, 6)
assert polynomials.residual < 1e-10

point = np.array([0.3, -0.2, 0.1])
for matrix in q.matrices:
    np.testing.assert_allclose(
        polynomials.evaluate(matrix @ point), polynomials.evaluate(point), atol=1e-10
    )

exponents = quadratic.basis.exponents
coefficients = polynomials.monomial_coefficients()[:, 0, :]
```

`coefficients[j, a]` multiplies the ordinary monomial with powers
`exponents[a]` in polynomial `j`. The returned polynomials span the space generated
by $q_1^2 + q_1 q_2 + q_2^2$ and $q_3^2$. Numerical basis vectors can mix these
polynomials, change signs, or change phases between runs; compare their spans.

For a nontrivial output, pass its `GammaRepresentation` to `intertwiner_basis`.
The returned maps satisfy $A\,\mathrm{Sym}^d(\rho(g))=\sigma(g)A$, so the
polynomial $f(x)=A\,q_d(x)$ satisfies $f(\rho(g)x)=\sigma(g)f(x)$.
Use `complexify()` explicitly when extending a real representation to complex
scalars. Complex polynomial evaluation is holomorphic in the supplied coordinates;
conjugate variables are not introduced automatically.

## Display the polynomials as LaTeX

Install `spgrep[latex]` to print each computed map as a scalar expression or a
column vector. In a notebook, render the reciprocal-vector example above with

```python
from IPython.display import Math, display

for formula in polynomials.to_latex(["q_1", "q_2", "q_3"]):
    display(Math(formula))
```

For example, one possible normalized basis is

$$
-\frac{\sqrt{10}}{5}(q_1^2+q_1q_2+q_2^2),\qquad q_3^2.
$$

The formatter keeps the solver's choice of basis. It looks for simple algebraic
numbers near each numerical coefficient, including its real and imaginary parts.
The default absolute tolerance is $10^{-12}$. Such matches are numerical
identifications. Unmatched coefficients appear as decimals. To inspect the
floating-point values, use `polynomials.to_latex(algebraic=False, atol=0)`.

## Interpret tensor and polynomial coordinates

The symmetric-power basis uses
$q_d(x)_\alpha=\sqrt{d!/\prod_i\alpha_i!}\,x^\alpha$. This is the normalized
symmetrized tensor basis associated with the input coordinates. In fractional
axes it need not be orthonormal in the physical metric. Monomial conversion
includes these normalization factors.

`quadratic.invariant_basis()` returns fixed **tensors** as columns.
`quadratic.intertwiner_basis(scalar)` returns invariant polynomial **coefficient
maps**. In nonorthogonal coordinates these are different spaces. The solver uses
inverse matrices for the dual action, without assuming that a fractional rotation
is unitary.

Nested powers preserve independent variables at each level. For example,
`GammaRepresentation.polar_vector(group).sym(2).sym(8)` describes degree-eight
polynomials in the six components of a symmetric second-rank tensor. Evaluation
takes six tensor components, not three vector components. The final compressed
dimension is 1287; the API never constructs the full $3^{16}$ tensor space.

The implementation still stores a dense matrix for every operation. Its
intertwiner projector has $(\dim U\,\dim W)^2$ entries and uses a dense SVD.
Start with small degrees and output spaces. High-degree performance and a Rust
backend have not been benchmarked in this implementation.

See the [API reference](../api/api_symmetry.md#polynomial-spaces-at-gamma) for
constructors, result shapes, and numerical tolerances.
