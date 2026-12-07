# Measures and subproblem

## Stationarity measure

[`stationarity_measure`](@ref)`(V)` takes ``V = [\nabla_{(j)}f_1(x)\ \cdots\ \nabla_{(j)}f_r(x)]`` and returns
``(G_j(x), \gamma)``:

| ``r`` | method |
| :--- | :--- |
| 1 | ``\|\nabla_{(j)} f_1(x)\|_\infty`` |
| 2 | golden-section search in ``t\in[0,1]``, ``\gamma = (t, 1-t)`` (the function is convex), 80 iterations, plus the endpoints |
| 3 | two nested golden-section searches over the triangle, 60 iterations in each search |
| ``\ge 4`` | linear program solved by HiGHS |

For ``r = 2, 3`` the value is that of a feasible ``\gamma``, hence an **upper bound** on ``G_j(x)``: when the test
of Step 7 holds, ``x^k`` is indeed ``\epsilon``-Pareto-stationary. With `stationarity_norm = :euclidean`, ``G_j``
is the Euclidean norm of the minimum-norm element of the convex hull, computed by [`BCDMO.qp_simplex`](@ref).

## Block subproblem

With ``g_i = \nabla_{(j)} f_i(x^k)`` and ``B_i = B_{i,(j)}(x^k)``, the models are

```math
\varphi_i(z) = \langle g_i, z\rangle + \tfrac12\langle B_i z, z\rangle + \sigma\|z\|^2 ,
\qquad \min_{z}\ \max_{1\le i\le r} \varphi_i(z).
```

A pair ``(s,\gamma)``, with ``\gamma\in\Delta^{r-1}``, is **acceptable** if ``\varphi_i(s)\le 0`` for all ``i``
(condition (6)) and ``\|\sum_i\gamma_i\nabla\varphi_i(s)\|\le\theta\|s\|`` (condition (7)). The manuscript only
requires an acceptable pair; [`solve_subproblem`](@ref) computes the exact minimizer, for which the residual of (7)
is zero up to rounding (the largest residual is stored in `max_residual`; below ``10^{-12}`` in all the
experiments):

| models | computation |
| :--- | :--- |
| linear, ``B_i = 0`` | ``\gamma`` minimizes ``\tfrac12\gamma^T V^TV\gamma`` over the simplex, ``s = -V\gamma/(2\sigma)`` |
| common matrix ``B_i = B`` | Cholesky of ``B + 2\sigma I``, ``W = (B+2\sigma I)^{-1}V``, ``\gamma`` minimizes ``\tfrac12\gamma^T V^T W\gamma``, ``s = -W\gamma`` |
| one matrix per objective, ``r \le 6`` | exact dual method: ``s(\gamma) = -(\sum_i\gamma_i H_i)^{-1}\sum_i\gamma_i g_i``, with ``H_i = B_i + 2\sigma I``; the concave dual is maximized over the simplex (bisection for ``r = 2``; for ``3\le r\le 6``, Newton's method on the simplex in which each step solves a quadratic problem over the simplex by enumeration of the faces, with an Armijo search) |
| one matrix per objective, ``r \ge 7`` | quadratically constrained problem solved by Clarabel |

`qp_simplex` (minimum of ``\tfrac12\gamma^TM\gamma`` over the simplex) uses the closed-form formula for ``r = 2``,
exact enumeration of the faces for ``3\le r\le 6``, and Clarabel for ``r\ge 7``.

!!! note "Why the exact dual method"
    With one matrix per objective, the absolute tolerance of a conic solver returned steps with
    ``\max_i\varphi_i(s) > 0`` when ``\sigma`` was large, which caused rejections, doublings of ``\sigma`` and
    discarded blocks. The dual method has no such tolerance. In the experiments, the second-order model uses one
    matrix common to all the objectives, solved by Cholesky, so this change does not affect any experiment.

## Step 5

``\lambda_{\min}(B_i + 2\sigma I)\ge\theta`` is tested by a Cholesky factorization of ``B_i + (2\sigma-\theta)I``;
without matrices, or when the problem declares the matrices positive semidefinite ([`curvature_psd`](@ref); true
for the power loss, false for the Cauchy-type loss), ``2\sigma\ge\theta`` suffices.
