# Conventions

**Coordinates.** A point of the torus is ``(\rho, \theta, \zeta)``, in this order, with ``\rho = 0`` at the axis and
``\rho = 1`` at the boundary. Both angles are in radians. ``\zeta`` is the full toroidal angle: one turn is ``2\pi``,
also with several field periods.

**Orientation.** The Jacobian ``\mathcal J = \mathbf e_\rho\cdot(\mathbf e_\theta\times\mathbf e_\zeta)`` is positive.
With `Cylindrical()`, ``X^1 = R + a\rho\cos\theta`` and ``X^2 = a\rho\sin\theta`` have this orientation. That map turns
from ``y`` towards ``x`` with growing ``\zeta``.

**Fluxes.** ``\Phi`` and ``\chi`` are the toroidal and the poloidal flux divided by ``2\pi``. A prime is the derivative in
``\rho``, and ``\iota = \chi'/\Phi'``.

**Stream function.** The field lines are straight in the angle ``\theta + \lambda``, so ``\lambda`` is added to the
angle with a plus sign.

**Energy.** ``W = \int |\mathbf B|^2/2 - p\,\mathrm dV`` over the full torus, with ``\mu_0 = 1``.

**Force.** `energy_and_force` returns the gradient of the energy, and not its negative. Its entries are derivatives in
the unknowns, so their size depends on the basis.

**Operators.** An operator is a tuple of derivative orders in ``(\rho, \theta, \zeta)``. The vector `q` holds the
operators of all fields in the order of [`MHDEquilibria.fields`](@ref).

**Unknowns.** The unknowns of the fields follow each other in the order of the model, whatever the order of the named
tuples that the caller gives. The order within a field is that of its `AffineSpace`.

**Modes.** The package knows no modes. For the bases of `SpectralBases` the phase is
``m\theta - n\,n_\mathrm{fp}\zeta``.

**Names of other packages.** `CoordinateMaps` has the functions `DF`, `J` and `g♭` and does not export them. Write
`CoordinateMaps.DF`, because other packages export functions with these names and other conventions.
