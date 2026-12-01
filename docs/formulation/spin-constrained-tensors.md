# Restricting a Γ representation to an invariant subspace

A physical constraint can limit the coordinates available to an order parameter
or response tensor before you impose crystal symmetry. For example, a
volume-preserving deformation has five independent strain components to first
order because its symmetric strain tensor has zero trace. Every Cartesian point-group
rotation preserves that constraint, even though it can mix the five components.
If you know a basis for the allowed space, you can compute how symmetry acts on
those coordinates and which combinations it leaves fixed.

Let the columns of $B$ be that basis, expressed in the coordinates of a parent
Γ representation $D$. A reduced coordinate vector $u$ then represents the
parent vector $Bu$. The subspace is invariant when every $D(g)$ maps its span
into itself. In that case the reduced action satisfies

$$
D(g)B = B D_{\mathrm{red}}(g).
$$

`restricted = parent.restrict_to_subspace(B)` checks column independence and
invariance. Its `representation` attribute holds the action in the supplied basis.
The columns of $B$ can come from a constraint equation, a calculation outside
spgrep, or an additional symmetry. To find vectors fixed by every group
operation, call `restricted.invariant_basis()`. Multiplying its columns by $B$
expresses those vectors in the parent coordinates.

## Strain-induced magnetization in a collinear magnet

Which strains can change the spin magnetization of a collinear magnet? Consider
a uniform strain at Γ in a tetragonal crystal. In the spin point group used here,
the fourfold lattice rotation leaves spin unchanged. Spin-only rotations about
the ordering axis $\mathbf n$ leave the lattice unchanged. Treating these actions
separately matters when spin–orbit locking can be neglected.
[Etxebarria et al., *Acta Cryst.* A **81**, 317–338 (2025)](https://doi.org/10.1107/S2053273325004127).

The fourfold rotation allows two scalar combinations linear in strain, the
in-plane dilation $\epsilon_{xx}+\epsilon_{yy}$ and the axial strain
$\epsilon_{zz}$. Each can induce a magnetization vector with three independent
components because this lattice rotation acts as the identity on spin. That
leaves six coefficients. A spin-only rotation leaves the applied strain fixed,
so it must also leave the induced magnetization fixed. Only vectors parallel
to $\mathbf n$ survive every rotation about that axis. The response therefore has
two independent coefficients,

$$
\Delta\mathbf M = \mathbf n
\big[a(\epsilon_{xx}+\epsilon_{yy}) + b\,\epsilon_{zz}\big].
$$

A general linear response maps six strain components to three magnetization
components, so its tensor has 18 entries. We already know from the continuous
spin symmetry that the output must lie along $\mathbf n$. Encode that information
in a matrix $B$ with six columns. Each column couples one strain component to
magnetization along $\mathbf n$. The example uses Cartesian axes and an ordering
axis tilted away from the lattice fourfold axis.

```python
import numpy as np

from spgrep.symmetry.context import CrystalFrame, SpaceGroupContext
from spgrep.symmetry.polynomial import GammaRepresentation
from spgrep.utils import get_symmetry_from_hall_number

rotations, translations = get_symmetry_from_hall_number(349)  # P4
frame = CrystalFrame.from_lattice(np.diag([1., 1., 2.]))
group = SpaceGroupContext.from_primitive_symmetry(frame, rotations, translations)
strain = GammaRepresentation.polar_vector(group).sym(2)
spin = GammaRepresentation(group, np.tile(np.eye(3), (group.order, 1, 1)))
response = spin @ strain  # The normalized Cartesian strain basis is self-dual.
assert response.invariant_basis().vectors.shape == (18, 6)

n = np.array([1., 2., 2.]) / 3
B = np.kron(n[:, None], np.eye(6))
restricted = response.restrict_to_subspace(B)
coefficients = restricted.invariant_basis().vectors
tensors = (restricted.embedding @ coefficients).T.reshape(-1, 3, 6)
assert tensors.shape == (2, 3, 6)
```

The fourfold rotation interchanges the $xx$ and $yy$ strain components.
Their sum and the axial strain survive as independent responses. The two
numerical tensors can mix the terms proportional to $a$ and $b$.

Each tensor maps a strain vector ordered as
$(\epsilon_{xx},\sqrt{2}\epsilon_{xy},\sqrt{2}\epsilon_{xz},
\epsilon_{yy},\sqrt{2}\epsilon_{yz},\epsilon_{zz})$ to $\Delta\mathbf M$.
For the coordinate conventions, see the [Γ polynomial guide](../howto/polynomial-equivariants.md#interpret-tensor-and-polynomial-coordinates).
