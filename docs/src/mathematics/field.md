# Coordinates and field

This page belongs to [`MHDEquilibria.kinematics`](@ref) and to the field of [`IdealMHD`](@ref), in
`src/flux_surface/density.jl`.

A code such as `def:field` on the pages of this part is the label of the same statement in the note
*Three-dimensional MHD equilibria with nested surfaces: definitions and derivations*. The note is not public.

## Nested coordinates

Let ``\mathbf x(\rho, \theta, \zeta)`` map ``[0,1]\times[0,2\pi]^2``, periodic in both angles and independent of
``\theta`` at ``\rho = 0``, onto a solid torus ``\Omega`` (`def:coordinates`). The tangent vectors and the Jacobian are

```math
\mathbf e_i = \partial_i\mathbf x, \qquad
\mathcal J = \mathbf e_\rho\cdot(\mathbf e_\theta\times\mathbf e_\zeta).
```

**Assumption.** For ``\rho > 0`` the map is injective up to the periods and ``C^2``, with ``\mathcal J > 0``. At the axis
the fields and the displacements stay bounded, and the area of the surface ``\rho`` tends to zero.

The surfaces ``\rho = \mathrm{const}`` are the flux surfaces. The gradients of the coordinates are the dual vectors of the
tangents:

```math
\nabla\rho = \frac{\mathbf e_\theta\times\mathbf e_\zeta}{\mathcal J}, \qquad
\nabla\theta = \frac{\mathbf e_\zeta\times\mathbf e_\rho}{\mathcal J}, \qquad
\nabla\zeta = \frac{\mathbf e_\rho\times\mathbf e_\theta}{\mathcal J}.
```

## The map as a composition

The code composes the map from two functions ``X^1``, ``X^2`` of ``(\rho, \theta, \zeta)`` and a reference map ``\mathbf f``:

```math
\mathbf x(\rho, \theta, \zeta) = \mathbf f\bigl(X^1, X^2, \zeta\bigr).
```

Let ``\mathbf t_1, \mathbf t_2, \mathbf t_3`` be the derivatives of ``\mathbf f`` in its three arguments, the columns of
`CoordinateMaps.DF`. The chain rule gives

```math
\mathbf e_\rho = X^1_\rho\mathbf t_1 + X^2_\rho\mathbf t_2, \qquad
\mathbf e_\theta = X^1_\theta\mathbf t_1 + X^2_\theta\mathbf t_2, \qquad
\mathbf e_\zeta = X^1_\zeta\mathbf t_1 + X^2_\zeta\mathbf t_2 + \mathbf t_3 .
```

Insert these into the triple product. Terms with two equal vectors vanish, so only ``\mathbf t_3`` of ``\mathbf e_\zeta``
contributes:

```math
\mathcal J = \bigl(X^1_\rho X^2_\theta - X^1_\theta X^2_\rho\bigr)\,J_{\mathbf f}, \qquad
J_{\mathbf f} = \mathbf t_1\cdot(\mathbf t_2\times\mathbf t_3).
```

`kinematics` returns ``\mathbf e_\theta``, ``\mathbf e_\zeta`` and ``\mathcal J`` from these formulas. The derivatives
``X^j_\zeta`` are needed: without them ``\mathbf e_\zeta`` is that of a shape that does not depend on ``\zeta``.

## The field

Given ``\Phi'(\rho)``, ``\chi'(\rho)`` and a periodic function ``\lambda(\rho, \theta, \zeta)``, the field is (`def:field`)

```math
\mathbf B = \frac{\mathbf b}{\mathcal J}, \qquad
\mathbf b = b^\theta\mathbf e_\theta + b^\zeta\mathbf e_\zeta, \qquad
b^\theta = \chi' - \Phi'\lambda_\zeta, \qquad
b^\zeta = \Phi'(1 + \lambda_\theta).
```

**Proposition** (`prop:field`, proved).

1. ``\nabla\cdot\mathbf B = 0`` and ``\mathbf B\cdot\nabla\rho = 0``.
2. ``\mathbf B = \nabla\Phi\times\nabla(\theta + \lambda) - \nabla\chi\times\nabla\zeta``.
3. The flux through a cross-section ``\zeta = \mathrm{const}`` of the torus ``\rho`` is ``2\pi\Phi(\rho)``, and the flux through a
   ribbon ``\theta = \mathrm{const}`` from the axis to ``\rho`` is ``2\pi\chi(\rho)``.
4. Along a field line, ``\mathrm d(\theta + \lambda)/\mathrm d\zeta = \iota = \chi'/\Phi'`` where ``b^\zeta \ne 0``.

*Proof.* (1) The divergence in coordinates is
``\mathcal J\,\nabla\cdot\mathbf B = \partial_\theta b^\theta + \partial_\zeta b^\zeta
= -\Phi'\lambda_{\zeta\theta} + \Phi'\lambda_{\theta\zeta} = 0``. The field has no component along ``\mathbf e_\rho``.

(2) The dual vectors satisfy ``\mathcal J\,\nabla\rho\times\nabla\theta = \mathbf e_\zeta`` and
``\mathcal J\,\nabla\rho\times\nabla\zeta = -\mathbf e_\theta``. Thus

```math
\mathcal J\,\nabla\Phi\times\nabla(\theta + \lambda)
 = \Phi'\bigl[(1 + \lambda_\theta)\,\mathbf e_\zeta - \lambda_\zeta\,\mathbf e_\theta\bigr], \qquad
-\mathcal J\,\nabla\chi\times\nabla\zeta = \chi'\,\mathbf e_\theta ,
```

and the sum is ``\mathbf b``.

(3) The surface element of ``\zeta = \mathrm{const}`` is ``\mathcal J\,\nabla\zeta\,\mathrm d\rho\,\mathrm d\theta``, and
``\mathcal J\,\mathbf B\cdot\nabla\zeta = b^\zeta``. The integral of ``\Phi'(1 + \lambda_\theta)`` over ``\theta`` is
``2\pi\Phi'``, because ``\lambda`` is periodic. The ribbon is the same with ``b^\theta`` and the integral over ``\zeta``.

(4) On a line ``\mathrm d\theta/\mathrm d\zeta = b^\theta/b^\zeta``, so

```math
\frac{\mathrm d(\theta + \lambda)}{\mathrm d\zeta}
 = (1 + \lambda_\theta)\,\frac{b^\theta}{b^\zeta} + \lambda_\zeta
 = \frac{\chi' - \Phi'\lambda_\zeta}{\Phi'} + \lambda_\zeta = \iota . \qquad\square
```

The field is thus free of divergence for every ``\lambda`` and every map, also after the discretisation: the identity (1) holds
at each point for the functions that the coefficients describe. The tests of the package compare the density with the
formula (2), which shares no expression with the code.

## The freedom of the poloidal angle

**Proposition** (`prop:relabel`, proved). Let ``\alpha(\rho, \theta, \zeta)`` be periodic with ``1 + \alpha_\theta > 0``, and

```math
\tilde{\mathbf x}(\rho, \theta, \zeta) = \mathbf x(\rho, \theta + \alpha, \zeta), \qquad
\tilde\lambda(\rho, \theta, \zeta) = \lambda(\rho, \theta + \alpha, \zeta) + \alpha .
```

Then ``(\tilde{\mathbf x}, \tilde\lambda)`` has the same surfaces, the same field in space and the same energy.

*Proof.* Take all quantities on the right at ``(\rho, \theta + \alpha, \zeta)``. The chain rule gives
``\tilde{\mathbf e}_\theta = (1 + \alpha_\theta)\,\mathbf e_\theta``,
``\tilde{\mathbf e}_\zeta = \mathbf e_\zeta + \alpha_\zeta\mathbf e_\theta`` and
``\tilde{\mathcal J} = (1 + \alpha_\theta)\,\mathcal J``, and further
``1 + \tilde\lambda_\theta = (1 + \alpha_\theta)(1 + \lambda_\theta)`` and
``\tilde\lambda_\zeta = \lambda_\zeta + \alpha_\zeta(1 + \lambda_\theta)``. Therefore

```math
\tilde{\mathbf b}
 = (1 + \alpha_\theta)\Bigl[\bigl(\chi' - \Phi'\lambda_\zeta - \Phi'\alpha_\zeta(1 + \lambda_\theta)\bigr)\mathbf e_\theta
 + \Phi'(1 + \lambda_\theta)(\mathbf e_\zeta + \alpha_\zeta\mathbf e_\theta)\Bigr]
 = (1 + \alpha_\theta)\,\mathbf b ,
```

so ``\tilde{\mathbf b}/\tilde{\mathcal J} = \mathbf B``. The energy is an integral over ``\Omega`` of quantities that did not
change. ``\square``

One equilibrium has therefore many descriptions. A discretisation breaks this freedom by its error only, so
the second derivative of the discrete energy has eigenvalues near zero, and their number grows with the
resolution. The package imposes no condition that selects a description.
