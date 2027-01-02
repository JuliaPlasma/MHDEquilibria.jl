# The quadrature

This page belongs to [`ToroidalQuadrature`](@ref) in `src/quadrature.jl`, and to the test of the field periods in
the constructor of [`NestedEquilibrium`](@ref).

## The rule

The energy is an integral over ``[0,1]\times[0,2\pi]^2``. Let ``0 \le r_0 < \dots < r_K`` be the breaks,
``(s_j, \omega_j)`` the Gauss–Legendre rule with ``n_\rho`` points on ``[0,1]``, and ``N`` the number of field
periods. The points and weights are

```math
\rho_{kj} = r_{k-1} + h_ks_j, \quad h_k = r_k - r_{k-1}, \qquad
\theta_a = \frac{2\pi}{n_\theta}\Bigl(a - \tfrac12\Bigr), \qquad
\zeta_b = \frac{2\pi}{N\,n_\zeta}\Bigl(b - \tfrac12\Bigr), \qquad
w_{kj} = h_k\,\omega_j\,\frac{(2\pi)^2}{n_\theta n_\zeta} .
```

The weight is that of the full torus: a step in ``\zeta`` is ``2\pi/(Nn_\zeta)``, and the ``N`` equal field periods
give the factor ``N``, so ``N`` cancels.

The rule integrates over ``r_0 \le \rho \le r_K``. The energy of the full domain needs ``r_0 = 0`` and ``r_K = 1``, and
the constructor does not test these two ends.

## The radial direction

**Proposition** (`prop:gauss` for a constant weight, proved). The Gauss–Legendre rule with ``n`` points integrates
the polynomials of degree at most ``2n - 1`` exactly, and its weights are positive. No rule with ``n`` points is
exact for the degree ``2n``.

*Proof.* Let ``\pi_n`` be the polynomial of degree ``n`` that is orthogonal to all polynomials of lower degree. It
changes its sign at ``n`` points in ``(0,1)``: with fewer points ``\sigma_i``, the product
``\pi_n\prod_i(s - \sigma_i)`` would have one sign and an integral that is not zero, against the orthogonality. So
``\pi_n`` has ``n`` simple zeros ``s_j`` in ``(0,1)``. Let the weights be the integrals of the Lagrange polynomials
``L_j`` of the zeros. Write a polynomial of degree at most ``2n - 1`` as ``f = \pi_ng + h`` with ``g`` and ``h`` of
degree at most ``n - 1``. Then ``\int f = \int h = \sum_j\omega_jh(s_j) = \sum_j\omega_jf(s_j)``. For ``f = L_j^2``
this gives ``\omega_j = \int L_j^2 > 0``. For any ``n`` points ``\sigma_j``, the polynomial
``\prod_j(s - \sigma_j)^2`` has the degree ``2n``, a positive integral and the sum zero. ``\square``

The functions of a spline basis are polynomials between two breaks only. This is why the rule is applied cell by
cell, and why the breaks of the quadrature contain those of the splines. No point lies on the axis ``\rho = 0``,
where ``\mathcal J`` vanishes.

## The angles

**Proposition** (`prop:trapezoid`, proved). Let ``\theta_a = 2\pi(a - 1 + \delta)/n`` for ``a = 1, \dots, n``, with
any offset ``\delta``, and ``A_n(f) = \frac1n\sum_af(\theta_a)``. Then

```math
A_n(e^{ik\theta}) = \begin{cases} e^{2\pi i\delta k/n}, & n \text{ divides } k,\\ 0, & \text{otherwise.}\end{cases}
```

The rule gives the mean of each trigonometric polynomial of degree at most ``n - 1``, for every offset.

*Proof.* ``A_n(e^{ik\theta}) = e^{2\pi i\delta k/n}\,\frac1n\sum_{a=1}^n e^{2\pi ik(a-1)/n}``, a geometric sum.
``\square``

In ``\zeta`` the same holds for the variable ``N\zeta``: a function with ``N`` field periods has the modes
``e^{ilN\zeta}``, and ``n_\zeta`` points are exact for ``|l| \le n_\zeta - 1``.

For a function with an absolutely convergent Fourier series ``\sum_k\hat f_ke^{ik\theta}``, the proposition gives the
error ``\sum_{l\ne0}\hat f_{ln}\,e^{2\pi i\delta l}``. If ``f`` is analytic in the strip
``|\operatorname{Im}\theta| < \eta`` with ``|f| \le F``, then a shift of the path of integration gives
``|\hat f_k| \le Fe^{-\eta|k|}``, and the error is at most ``2F/(e^{\eta n} - 1)``. It decreases exponentially in the
number of points.

**Why midpoints.** The offset changes the phases in the error and not the degree of exactness or the bound. The
midpoints, ``\delta = \frac12``, are therefore as exact as the points from zero on. They are the points of the code
GVEC, so values on the same grid can be compared without an interpolation.

## The energy density

The density contains ``1/\mathcal J``. It is no polynomial in ``\rho`` and no trigonometric polynomial in general, so
**no number of points is exact for every state**. In the angles, a Fourier basis and an analytic map give an analytic
density where ``\mathcal J \ne 0``, and the error decreases exponentially. In the radius the density is smooth between
two breaks away from the axis, and there the error of the Gauss rule decreases at the order ``2n_\rho`` in the widths
of the cells. The width ``\eta`` and the derivatives are not known in advance, so the error of a given quadrature is
*measured*, by a comparison with more points, as in [the manual](../manual/problem.md#The-quadrature).

## Field periods

**Proposition** (`prop:periods`, proved). Let ``a = 2\pi/N``, and let ``C`` be a rotation and ``\mathbf d`` a constant
vector with ``\mathbf f(q^1, q^2, \zeta + a) = C\,\mathbf f(q^1, q^2, \zeta) + \mathbf d``. Let ``X^1``, ``X^2`` and
``\lambda`` have the period ``a`` in ``\zeta``. Then ``\mathcal J`` and ``|\mathbf B|^2`` have this period, and the
energy is ``N`` times the integral over one period.

*Proof.* ``\mathbf x(\rho, \theta, \zeta + a) = C\,\mathbf x(\rho, \theta, \zeta) + \mathbf d``, so the tangent vectors
at ``\zeta + a`` are those at ``\zeta`` multiplied by ``C``. A rotation keeps their products and their determinant. The
numbers ``b^\theta`` and ``b^\zeta`` have the period ``a``. ``\square``

The constructor tests the two hypotheses by their consequences. It compares the values and the derivatives in
``\zeta`` of one function of each basis, whose coefficients have no symmetry, and the metric
``\mathbf t_i\cdot\mathbf t_j`` of the map at ``(q^1, q^2) = (1, \frac12)``, both at ``\zeta_b`` and at
``\zeta_b + a``. The tolerance is ``\sqrt\varepsilon``, relative to the largest value. This is a test at points and no
proof. The entries of the metric have different dimensions and one common tolerance, so in `Float32` the test can
miss a difference for a torus whose size is far from 1, and for a variation that is small relative to the torus.
