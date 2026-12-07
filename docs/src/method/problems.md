# Test problems

## Interface

A problem is a subtype of [`AbstractMOProblem`](@ref) with [`nobjectives`](@ref), [`nvariables`](@ref),
[`objectives`](@ref) and [`block_jacobian`](@ref)`(P, x, idx)` (the ``|idx|\times r`` matrix of partial gradients).
Optional: [`objectives_step`](@ref) (``F`` at a point that differs from ``x`` only in block `idx`, cheap when the
problem keeps state), [`curvature_matrices`](@ref) (the matrices ``B_{i,(j)}``; `nothing` gives the linear model),
[`curvature_bound`](@ref) and [`curvature_psd`](@ref).

## Family 1: ℓp regression ([`LpRegression`](@ref))

```math
f_i(x) = \sum_{l} \varrho\big((A_ix-b_i)_l\big),
```

with the loss

```math
\varrho(t) = \frac{|t|^{p_i}}{p_i} \qquad (\texttt{loss = :power}, \text{ convex})
```

or the Cauchy-type loss (with ``p_i = 2``, the usual Cauchy loss)

```math
\varrho(t) = \log\big(1+|t|^{p_i}\big) \qquad (\texttt{loss = :cauchy}, \text{ nonconvex}),
```

and ``1 < p_i \le 2``; the gradient is ``(p_i-1)``-Hölder. With the Cauchy-type loss, ``\varrho''(t) < 0`` for
``|t|^p > p-1``, so the ``f_i`` are not convex, and the Hölder bounds are the same.

- **Construction (a)** ([`lp_regression_same_matrix`](@ref)): ``A_i = A`` for all ``i``, with independent
  ``b_i\sim N(0,I)`` (seed 2 in the experiments).
- **Construction (b)** ([`lp_regression_split_rows`](@ref)): the rows of ``A`` are randomly partitioned into ``r``
  groups of nearly equal sizes, ``A_1,\dots,A_r``, with ``b_i\sim N(0,I)`` (seed 2).
- **Second-order model** (`use_hessian = true`): ``B_{i,(j)} = A_{i,(j)}^T \tilde D_i A_{i,(j)}``, with the second
  derivative of the loss truncated at ``D = 1`` (clipped to ``[-D, D]`` for the Cauchy-type loss, where it can be
  negative); `common_hessian = true` uses the mean ``(1/r)\sum_i B_{i,(j)}`` for all the objectives (subproblem
  with a single Cholesky factorization); blocks with more than `hessian_max_size` coordinates use the linear model.
  In the experiments, `hessian_max_size = 2000` (model `:hess`), so block 0 also has a dense Hessian when
  ``n\le 2000`` (ch7-8-b2, Franz7, synthetic instance with ``n = 2000``); the second-order block-0-only variant
  uses 5000 (model `:hess_total`).
- **Residual cache.** The problem stores ``A_ix-b_i``, the weights and the values at the current iterate. A step
  in block ``j`` changes only the rows in which ``A_i(:,J_j)`` has nonzero entries, so a partial gradient or an
  evaluation at the trial point costs ``\mathrm{nnz}(A_i(:,J_j))``. The cache is recomputed from scratch every 1000
  accepted steps.

**Data.** [`synthetic_matrix`](@ref)`(m, n; density, seed)` (sparse Gaussian, no zero column);
[`scale_blocks`](@ref) multiplies the columns of block ``j`` by ``10^{c(j-1)/(q-1)}``, so the block scales range
from 1 to ``10^c``; [`read_matrix`](@ref) reads a Matrix Market file. Synthetic instances of the experiments:

| ``n`` | ``m`` | density | block size | ``q`` |
| :--- | :--- | :--- | :--- | :--- |
| 50 | 200 | 0.1 | 5 | 10 |
| 1000 | 3000 | 0.005 | 50 | 20 |
| 2000 | 6000 | 0.002 | 100 | 20 |
| 5000 | 15000 | 0.001 | 100 | 50 |

Family 1 with ``r = 3`` (Table 1) uses construction (b) of a ``300\times50`` matrix with density 0.1, blocks of
size 5 and ``p = (1.5, 1.7, 1.9)``.

## Real matrices

Nine matrices from the SuiteSparse collection [Davis2011University](@cite), the same ones used in the scalar case
[Amaral2026Flexible](@cite). The names are the identifiers of the collection, which inherited them from Jean-Guillaume
Dumas's collection of integer matrices (prefix `JGD_` of the groups); the collection does not explain the
acronyms. All are of the type "combinatorial problem", with integer entries. We use ``q = 10`` consecutive blocks of
size ``\lceil n/10\rceil``.

| Matrix | Group | Origin | Rows | Columns (``n``) | Nonzeros |
| :--- | :--- | :--- | ---: | ---: | ---: |
| ch6-6-b3 | JGD\_Homology | simplicial complexes (homology), V. Welker | 5,400 | 2,400 | 21,600 |
| ch7-8-b2 | JGD\_Homology | same | 11,760 | 1,176 | 35,280 |
| mk10-b3 | JGD\_Homology | same | 4,725 | 3,150 | 18,900 |
| Franz5 | JGD\_Franz | cohomology of rings, M. Franz | 7,382 | 2,882 | 44,056 |
| Franz6 | JGD\_Franz | same | 7,576 | 3,016 | 45,456 |
| Franz7 | JGD\_Franz | same | 10,164 | 1,740 | 40,424 |
| Franz8 | JGD\_Franz | same | 16,728 | 7,176 | 100,368 |
| Franz9 | JGD\_Franz | same | 19,588 | 4,164 | 97,508 |
| Franz10 | JGD\_Franz | same | 19,588 | 4,164 | 97,508 |

Source: the matrix pages at [sparse.tamu.edu](https://sparse.tamu.edu/) (groups
[JGD\_Homology](https://sparse.tamu.edu/JGD_Homology) and [JGD\_Franz](https://sparse.tamu.edu/JGD_Franz)).

## Family 2 ([`LinearPower`](@ref))

```math
f_i(x) = \langle a_i, x\rangle + \tfrac1p\sum_{l=1}^n |x_l|^p ,
```

[`linear_power_blocks`](@ref)`(blocks, r; p, overlap = ω, seed)`: the blocks are assigned to the objectives
alternately; on its own blocks, ``a_i`` is standard normal, and on the other blocks it is standard normal times
``\omega``. With ``\omega = 0``, ``G_j(0) = 0`` for every proper block and ``G(0) > 0``. In the experiments:
``r = 2``, ``p = 1.5``, ``n = 100``, blocks of size 5.

## Others

- [`JOS1`](@ref): ``f_1 = \|x\|^2/n``, ``f_2 = \|x - 2\cdot\mathbf 1\|^2/n`` (tests).
- [`Scalarized`](@ref): weighted sum ``\sum_i w_if_i`` as a problem with ``r = 1`` (the scalar block method); used
  in the weighted-sum fronts.
- FF1 [Fonseca1995Overview](@cite) with ``a = \mathbf 1/\sqrt n``: ``f_{1,2}(x) = 1-\exp(-\|x\mp a\|^2)``; defined
  in `experiments/instances.jl` (used in Fig. S3 and in front F6 of Table S2).
