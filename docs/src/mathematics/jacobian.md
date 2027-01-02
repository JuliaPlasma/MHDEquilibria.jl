# The sign of the Jacobian

This page belongs to [`MHDEquilibria.jacobian_extrema`](@ref) and to the test for a fold in
`src/flux_surface/energy.jl`. The assumption ``\mathcal J > 0`` is that of the
[nested coordinates](@ref "Nested coordinates").

## Why the sign belongs to the energy

Let a sequence of states approach a state where the in-plane part
``D = X^1_\rho X^2_\theta - X^1_\theta X^2_\rho`` of the Jacobian is zero at a quadrature point, with
``J_{\mathbf f} > 0`` and ``b^\zeta \ne 0``. The vectors ``\mathbf t_1, \mathbf t_2, \mathbf t_3`` are
independent there, and ``\mathbf b`` has the component ``b^\zeta`` along ``\mathbf t_3``. So
``|\mathbf b|^2`` has a positive limit, and

```math
\ell = \frac{|\mathbf b|^2}{2\mathcal J} - p\,\mathcal J \longrightarrow
\begin{cases} +\infty & \text{from } \mathcal J > 0,\\ -\infty & \text{from } \mathcal J < 0.\end{cases}
```

The energy is thus a barrier on the side of the valid maps. A continuous path with a bounded discrete energy
does not cross it, but a minimiser takes finite steps and can jump over it. On the other side the formula has
no lower bound. The value ``+\infty`` for ``\mathcal J \le 0`` continues the barrier and is part of the
definition of the discrete energy.

## Why the test reads ``\mathcal J/\rho``

Near the axis, a smooth function of the cross-section has the form
``X^j = X^j_0(\zeta) + \rho\,(a_j(\zeta)\cos\theta + b_j(\zeta)\sin\theta) + O(\rho^2)``. Then

```math
\begin{aligned}
X^1_\rho X^2_\theta - X^1_\theta X^2_\rho
 &= \rho\,\bigl[(a_1\cos\theta + b_1\sin\theta)(b_2\cos\theta - a_2\sin\theta)\\
 &\qquad - (b_1\cos\theta - a_1\sin\theta)(a_2\cos\theta + b_2\sin\theta)\bigr] + O(\rho^2)\\
 &= \rho\,(a_1b_2 - a_2b_1) + O(\rho^2),
\end{aligned}
```

and ``\mathcal J/\rho`` tends to ``(a_1b_2 - a_2b_1)\,J_{\mathbf f}(X^1_0, X^2_0, \zeta)``. This limit is
positive for a map that is valid up to the axis, whereas ``\mathcal J`` tends to zero for every map. A bound on
``\mathcal J`` itself would refuse a valid map whose first radial cell is thin: in `Float32`, a cell of the width
``10^{-6}`` has points where ``\mathcal J`` is less than ``100\,\varepsilon`` times its largest value.

## The bound

Let ``j_-`` and ``j_+`` be the smallest and the largest value of ``\mathcal J/\rho`` at the quadrature points. The
map is refused if

```math
j_- \le 100\,\varepsilon\,\max(|j_-|, |j_+|),
```

with the ``\varepsilon`` of the number type of the quadrature. The bound is relative because ``\mathcal J`` has the
dimension of a volume: with an absolute bound, a small torus would be refused. The factor 100 is a choice and no
result of a theory. For a map that is left-handed everywhere, ``j_- < 0``, and the test refuses it too.

**A `NaN` is the exception.** If a value or a derivative of a field is `NaN` at a quadrature point, the map is not
refused, whatever ``j_-`` is, and the energy is `NaN` and not `Inf`. A `NaN` in ``\lambda``, for example, does not enter
``\mathcal J``, so a left-handed map with it still satisfies the inequality.

## What is not tested

``\mathcal J > 0`` at finitely many points shows the sign at these points only. Nothing is known between them,
unless a bound on the derivatives of ``\mathcal J`` is added, which the package does not have. A positive Jacobian
on the whole torus gives a map that is locally invertible. It does not exclude that two distant parts of the torus
overlap.
