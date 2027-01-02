# Energy, force and second derivative

This page belongs to [`MHDEquilibria.density`](@ref) in `src/flux_surface/density.jl`, to the profiles in
`src/profiles.jl`, and to [`energy`](@ref), [`energy_and_force`](@ref) and [`hessian_product`](@ref) in
`src/flux_surface/energy.jl`. It uses the notation of [Coordinates and field](field.md).

## The energy

For a prescribed pressure ``p(\rho)`` and ``\mu_0 = 1``, the energy is (`def:energy`)

```math
W[\mathbf x, \lambda] = \int_\Omega\Bigl(\frac{|\mathbf B|^2}{2} - p\Bigr)\mathrm dV
 = \int_0^1\!\!\int_0^{2\pi}\!\!\int_0^{2\pi}\ell\,\,\mathrm d\zeta\,\mathrm d\theta\,\mathrm d\rho,
\qquad \ell = \frac{|\mathbf b|^2}{2\mathcal J} - p\,\mathcal J .
```

The second form inserts ``\mathrm dV = \mathcal J\,\mathrm d\rho\,\mathrm d\theta\,\mathrm d\zeta`` and
``\mathbf B = \mathbf b/\mathcal J``. [`MHDEquilibria.density`](@ref) is ``\ell``. The profiles ``\Phi'``,
``\chi'`` and ``p`` are functions of the label ``\rho`` and do not vary with the map. This is why the pressure has a
minus sign: the work that the plasma does at a given pressure lowers the energy.

With a prescribed current, ``\chi'`` is an unknown that the current determines. This package does not solve for it:
its energy is the one above for the vector ``\chi'`` of the problem.

## The first variation

Let ``\boldsymbol\xi = \delta\mathbf x`` at fixed ``(\rho, \theta, \zeta)`` and ``\eta = \delta\lambda``.

**Proposition** (`prop:variation`, proved under the assumption of [Nested coordinates](@ref)).

```math
\delta W = -\int_\Omega\boldsymbol\xi\cdot(\mathbf J\times\mathbf B - \nabla p)\,\mathrm dV
 - \oint_{\partial\Omega}\Bigl(\frac{|\mathbf B|^2}{2} + p\Bigr)\boldsymbol\xi\cdot\mathbf n\,\mathrm dS
 - \int\Phi'\,\eta\,\mathcal J J^\rho\,\mathrm d\rho\,\mathrm d\theta\,\mathrm d\zeta ,
```

with ``\mathbf J = \nabla\times\mathbf B``,
``\mathcal J J^\rho = \partial_\theta B_\zeta - \partial_\zeta B_\theta`` and ``B_i = \mathbf B\cdot\mathbf e_i``.

*Proof.* The tangent vectors vary by ``\partial_i\boldsymbol\xi``, so

```math
\delta\mathcal J = \mathcal J\,\nabla\cdot\boldsymbol\xi, \qquad
\delta\mathbf b = b^\theta\boldsymbol\xi_\theta + b^\zeta\boldsymbol\xi_\zeta + \mathbf c
 = \mathcal J\,\mathbf B\cdot\nabla\boldsymbol\xi + \mathbf c, \qquad
\mathbf c = \Phi'(\eta_\theta\mathbf e_\zeta - \eta_\zeta\mathbf e_\theta).
```

From ``\delta\ell = \mathbf B\cdot\delta\mathbf b - (|\mathbf B|^2/2 + p)\,\delta\mathcal J`` follows

```math
\delta W = \int_\Omega\Bigl[\mathbf B\cdot(\mathbf B\cdot\nabla\boldsymbol\xi)
 - \Bigl(\frac{|\mathbf B|^2}{2} + p\Bigr)\nabla\cdot\boldsymbol\xi\Bigr]\mathrm dV
 + \int\mathbf B\cdot\mathbf c\,\,\mathrm d\rho\,\mathrm d\theta\,\mathrm d\zeta .
```

Since ``\nabla\cdot\mathbf B = 0``, the first term is
``\nabla\cdot((\boldsymbol\xi\cdot\mathbf B)\mathbf B) - \boldsymbol\xi\cdot(\mathbf B\cdot\nabla\mathbf B)``, and the
divergence integrates to zero because ``\mathbf B\cdot\mathbf n = 0``. Integration by parts of the second term gives
the integral over the boundary and ``\int\boldsymbol\xi\cdot\nabla(|\mathbf B|^2/2 + p)\,\mathrm dV``. The terms at
the axis vanish by the assumption. With
``\mathbf J\times\mathbf B = \mathbf B\cdot\nabla\mathbf B - \nabla|\mathbf B|^2/2`` the integral over ``\Omega`` is that
of the proposition. The last term is ``\int\Phi'(\eta_\theta B_\zeta - \eta_\zeta B_\theta)``, and integration by parts in
the periodic angles finishes the proof. ``\square``

For a fixed boundary the energy is thus stationary in the map exactly where
``\mathbf J\times\mathbf B = \nabla p``. The equation for ``\lambda`` is ``J^\rho = 0`` where ``\Phi' \ne 0``, and it
follows from the force balance.

## The discrete energy

Let the fields have the coefficients ``c = c_0 + \mathsf Py`` with the unknowns ``y``. The model names the operators
``\partial^{\alpha_1}, \dots, \partial^{\alpha_m}`` of its fields. At the quadrature point ``x_i`` they give the vector
``q_i = (\mathsf E c)_i \in \mathbb R^m``, where the matrix ``\mathsf E`` is the evaluation of the bases. With the
weights ``w_i``, the discrete energy is

```math
W_h(y) = \sum_i w_i\,\ell(q_i; x_i), \qquad q = \mathsf E(c_0 + \mathsf Py),
```

where the smallest ``\mathcal J/\rho`` at the points is larger than [the bound](jacobian.md#The-bound), a small positive
multiple of the largest one, and ``W_h = +\infty`` elsewhere. For [`IdealMHD`](@ref), ``m = 10``. All of the physics
is in ``\ell``, and all of the discretisation in ``\mathsf E``, ``\mathsf P`` and ``w``.

## The force is the transpose of the evaluation

**Proposition** (`prop:transpose`, proved). Where ``W_h`` is finite,

```math
\nabla W_h = \mathsf P^\top\mathsf E^\top\bar q, \qquad \bar q_i = w_i\,\partial_q\ell(q_i; x_i).
```

*Proof.* The set where ``W_h`` is finite is open, because a strict inequality between continuous functions defines it.
All ``\mathcal J(q_i)`` are positive there, so ``\ell`` is differentiable. The vector
``q`` is affine in ``y`` with the matrix ``\mathsf E\mathsf P``. The chain rule gives
``\partial W_h/\partial y_j = \sum_i w_i\,\partial_q\ell(q_i)\cdot(\mathsf E\mathsf P)_{ij}``. ``\square``

The code evaluates this from right to left. `ForwardDiff` gives ``\partial_q\ell``, the derivative of a function of
``m`` variables, at each point. `assemble_dual!` applies ``\mathsf E^\top``, and `FunctionSpacesBase.restrict` applies
``\mathsf P^\top``. No step depends on the formula of ``\ell``.

The gradient is that of the **discrete** energy, without an error of the quadrature, for every number of points. It
equals the first variation above only up to the errors of the quadrature and of the bases. A vanishing discrete force
is thus no proof of force balance at a point.

## The Hessian–vector product

**Proposition** (`prop:transpose`, proved). Where ``W_h`` is finite and ``\ell`` is ``C^2``,

```math
\nabla^2W_h\,v = \mathsf P^\top\mathsf E^\top\,\delta\bar q, \qquad
\delta\bar q_i = w_i\,\partial_q^2\ell(q_i; x_i)\,\delta q_i, \qquad \delta q = \mathsf E\mathsf Pv .
```

*Proof.* Differentiate ``\nabla W_h(y + tv)`` at ``t = 0``. The matrices are constant, and
``q(y + tv) = q + t\,\delta q``. ``\square``

The change ``\delta q`` contains no ``c_0``: the boundary does not move with ``v``. The code computes
``\delta\bar q_i`` as the derivative of ``\partial_q\ell(q_i + t\,\delta q_i)`` in ``t``, by a dual number in the
gradient, and forms no matrix of the problem. One product costs two evaluations and one transpose. The symmetry of
``\partial_q^2\ell`` makes the product symmetric, up to round-off.

## The second variation

The product ``v\cdot\nabla^2W_h\,v`` is a discretisation of twice the second-order term of the energy. For each of the
three maps of `CoordinateMaps`, ``\mathbf f`` is affine in ``(X^1, X^2)`` at fixed ``\zeta``, so a linear path of the
unknowns is the linear path ``\mathbf x + t\boldsymbol\xi``, ``\lambda + t\eta``. Let

```math
\boldsymbol\beta_1 = \mathbf B\cdot\nabla\boldsymbol\xi + \mathbf c/\mathcal J, \qquad
\boldsymbol\beta_2 = \Phi'(\eta_\theta\boldsymbol\xi_\zeta - \eta_\zeta\boldsymbol\xi_\theta)/\mathcal J, \qquad
d = \nabla\cdot\boldsymbol\xi, \qquad d_2 = \tfrac12\bigl(d^2 - \operatorname{tr}(\nabla\boldsymbol\xi)^2\bigr),
```

where ``\operatorname{tr}(\nabla\boldsymbol\xi)^2`` is the trace of the square of the matrix.

**Proposition** (`prop:second`, proved).
``W[\mathbf x + t\boldsymbol\xi, \lambda + t\eta] = W + t\,\delta W + t^2Q + O(t^3)`` with

```math
Q = \int_\Omega\Bigl[\tfrac12|\boldsymbol\beta_1|^2 + \mathbf B\cdot\boldsymbol\beta_2 - d\,\mathbf B\cdot\boldsymbol\beta_1
 + \tfrac12|\mathbf B|^2(d^2 - d_2) - p\,d_2\Bigr]\mathrm dV .
```

*Proof.* ``\mathbf b`` is bilinear in ``(1, \lambda)`` and ``\mathbf x``, so its path
``\mathbf b_t = \mathcal J(\mathbf B + t\boldsymbol\beta_1 + t^2\boldsymbol\beta_2)`` ends there. The Jacobian is
``\mathcal J_t = \mathcal J\det(1 + t\nabla\boldsymbol\xi) = \mathcal J(1 + td + t^2d_2 + O(t^3))``, and therefore
``\mathcal J/\mathcal J_t = 1 - td + t^2(d^2 - d_2) + O(t^3)``. The coefficient of ``t^2`` in
``|\mathbf b_t|^2/2\mathcal J_t - p\,\mathcal J_t`` is ``\mathcal J`` times the bracket. ``\square``

The integrand has terms of both signs. An equilibrium is a stationary point of the energy and need not be a minimum.

## What is proved, measured and assumed

- *Proved* on this page: the first and the second variation, and the formulas of the force and of the Hessian–vector
  product for exact arithmetic.
- *Measured* by the tests of the package: the force agrees with the derivative of the energy by dual numbers to
  ``1000\,\varepsilon``, and the product with that of the force to ``2000\,\varepsilon``, relative to the norms. This
  holds for three maps in `Float32` and `Float64`, and for the cylindrical map in `BigFloat`. The energies of a
  circular torus and of a circular cylinder agree with closed forms in the three number types.
- *Assumed*: the regularity of the map and of the fields at the axis. The space of the coefficients provides
  that of the map and of ``\lambda``. The caller provides that of the profiles: ``\Phi'`` and ``\chi'`` vanish at the
  axis like ``\rho``. With ``\Phi' = 1``, the torus of the [first example](../manual/first_example.md) has
  ``|\mathbf B| = 1/(a^2\rho)``, which is unbounded at the axis. The package tests only that the profiles are finite at
  the quadrature points, and it accepts this one.
