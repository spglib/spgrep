# Representation theory for symmetry

Look up operations on crystallographic symmetry, including little groups, tensor bases, and cell transformations.

!!! info "Before you start"

    This reference assumes the [coordinate conventions](../conventions.md).
    For background or a worked example, use the [tutorials](../examples/examples.md).

## Group

::: spgrep.symmetry.group

## Crystallographic contexts

`CrystalFrame` retains direct lattice vectors as rows and derives the reciprocal
basis without a factor of $2\pi$. `SpaceGroupContext` validates an ordered set of
primitive-cell representatives and retains their lattice-translation carries.
`WaveVector` stores an unreduced reciprocal label in that context.

These types do not search for symmetry or convert conventional cells. Use the
[primitive-symmetry guide](../howto/primitive-symmetry.md) to prepare input.
Array inputs are copied into immutable storage. Separate contexts require an
explicit coordinate and operation correspondence even if their groups are isomorphic.

::: spgrep.symmetry.context

## Representation

::: spgrep.symmetry.representation

## Enumeration of irreps

::: spgrep.symmetry.enumerate

## Point group database

::: spgrep.symmetry.pointgroup

## Symmetry-adapted tensor

::: spgrep.symmetry.tensor

## Polynomial spaces at Gamma

`GammaRepresentation` describes actions with trivial primitive translations.
Its symmetric powers retain normalized monomial coordinates. Fixed tensors and
polynomial coefficient maps have separate result types; these differ in
nonorthogonal crystallographic coordinates. See the
[polynomial guide](../howto/polynomial-equivariants.md) for a complete example.

## Polynomial spaces on a little group

For polynomials on one arm of a wave-vector star, import the matrices and
operation mapping returned by `get_spacegroup_irreps_from_primitive_symmetry`
with `real=False`. For example, given a primitive context `group` and a
`WaveVector` named `k` in that context:

```python
from spgrep import get_spacegroup_irreps_from_primitive_symmetry
from spgrep.symmetry.polynomial import LittleGroupRepresentation

irreps, mapping = get_spacegroup_irreps_from_primitive_symmetry(
    group.rotations, group.translations, k.fractional
)
for matrices in irreps:
    amplitude = LittleGroupRepresentation(k, matrices, mapping_little_group=mapping)
    scalar = amplitude.sym(0)
    quartics = amplitude.sym(4).intertwiner_basis(scalar)
```

Each result is equivariant under lattice translations and the operations of
the input little group. If a glide squares to a lattice translation with
phase `-1`, a one-dimensional glide eigenvalue is `±i`. Its square is odd
under the glide, while its fourth power transforms as a scalar.

::: spgrep.symmetry.polynomial

## Transformation of symmetry operations

::: spgrep.symmetry.transform

## Subgroup enumeration

::: spgrep.symmetry.subgroup

## Next steps

Continue with the [core functions](api_core.md).
