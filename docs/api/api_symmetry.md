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

## Transformation of symmetry operations

::: spgrep.symmetry.transform

## Subgroup enumeration

::: spgrep.symmetry.subgroup

## Next steps

Continue with the [core functions](api_core.md).
