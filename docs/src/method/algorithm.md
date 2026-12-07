# Algorithm 1

We consider the problem

```math
\min_{x\in\mathbb{R}^n}\ F(x) = (f_1(x),\dots,f_r(x)),
```

with the ``f_i`` continuously differentiable and not necessarily convex. Minimizing ``F`` means seeking
**Pareto-optimal** points: ``x^*`` is Pareto-optimal if there is no ``x`` with ``f_i(x)\le f_i(x^*)`` for all ``i``
and ``f_i(x)<f_i(x^*)`` for some ``i``, that is, no objective can decrease without another one increasing. The
corresponding first-order necessary condition is **Pareto stationarity**: there exists ``\gamma\in\Delta^{r-1}``
(the unit simplex) with ``\sum_i\gamma_i\nabla f_i(x^*)=0``; equivalently, there is no direction that decreases
all the objectives at the same time [Fliege2000Steepest](@cite).

The variables are partitioned into ``q`` proper blocks ``J_1,\dots,J_q``; block 0 is the whole space. For a block
``j``, ``U_j`` is the matrix formed by the columns of the identity with indices in ``J_j``,
``s_{(j)}\in\mathbb{R}^{n_j}`` is a step in the block, and ``\nabla_{(j)} f_i(x) = U_j^T\nabla f_i(x)`` is the
restriction of the gradient to the coordinates of the block.

**Hölder-continuous gradient in each block.** For each objective ``i`` and block ``j`` there exist ``H_{i,j}>0``
and ``\beta_{i,j}\in(0,1]`` such that

```math
\|\nabla_{(j)}f_i(x+U_js_{(j)})-\nabla_{(j)}f_i(x)\| \le H_{i,j}\,\|s_{(j)}\|^{\beta_{i,j}}
\quad\text{for all } x \text{ and all } s_{(j)} .
```

That is, the partial gradient of ``f_i`` in block ``j`` varies in a controlled way when only the variables of that
block change; with ``\beta_{i,j}=1``, this is the Lipschitz condition. This condition implies the inequality used
in the analysis of the manuscript (Assumption 1),
``f_i(x+U_js_{(j)}) \le f_i(x)+\langle\nabla_{(j)}f_i(x),s_{(j)}\rangle+L_{i,j}\|s_{(j)}\|^{1+\beta_{i,j}}``, with
``L_{i,j}=H_{i,j}/(1+\beta_{i,j})``. The constants of each block never need to be larger than those of block 0
and may be much smaller, which allows larger steps. For ``\ell_p`` regression with ``p\in(1,2]``, it holds with
``\beta_{i,j}=p-1``.

The model matrices ``B_{i,(j)}(x)`` are symmetric, with ``\|B_{i,(j)}(x)\|\le B`` for some ``B\ge1``
(Assumption 2); in the linear model, ``B_{i,(j)}=0``. A doubling in Step 5 occurs only if ``\sigma<(B+\theta)/2``.

The **stationarity measure in block j** is

```math
G_j(x) = \min_{\gamma\in\Delta^{r-1}} \Big\| \sum_{i=1}^r \gamma_i \nabla_{(j)} f_i(x) \Big\|_\infty ,
\qquad G(x) = G_0(x),
```

and ``x`` is ``\epsilon``-Pareto-stationary when ``G(x)\le\epsilon``.

## Steps

Given: ``x^0``, ``\alpha\in(0,1)``, ``\theta>0``, ``\epsilon\in(0,1)``, ``\sigma_0\ge 1``; one parameter
``\sigma_\ell = \sigma_0`` per block ``\ell = 0,\dots,q``.

1. ``C \leftarrow \{1,\dots,q\}``.
2. If ``C = \emptyset``, go to Step 7; otherwise, choose ``j \in C`` (the manuscript does not fix the choice; the
   code uses cyclic order, the default, or random order, `selection = :random`).
3. If ``G_j(x^k) \le \epsilon``, remove ``j`` from ``C`` and return to Step 2.
4. ``\sigma \leftarrow \sigma_j``.
5. While ``\lambda_{\min}(B_{i,(j)}(x^k) + 2\sigma I) < \theta`` for some ``i``, double ``\sigma``. Compute an
   acceptable pair ``(s,\gamma)`` of the block subproblem ([Measures and subproblem](subproblem.md)) and
   ``x^{\rm trial} = x^k + U_j s``.
6. If ``f_i(x^{\rm trial}) \le f_i(x^k) - \alpha\epsilon^2/(16\sigma)`` for all ``i``, accept the step and update
   the parameters (rule below); otherwise, double ``\sigma`` and return to Step 5.
7. If ``G_0(x^k) \le \epsilon``, stop; otherwise, take ``j = 0`` (joint step in all the variables) and go to
   Step 4.

The only stopping test is ``G(x^k)\le\epsilon`` in Step 7, so the returned point is
``\epsilon``-Pareto-stationary. ``G_0`` is computed only when all the proper blocks have passed the test of
Step 3.

!!! note "Difference from the manuscript: limit on doublings in Step 6"
    The implementation follows the steps above, with one difference: the number of consecutive rejections of the
    same step in Step 6, that is, of doublings of ``\sigma`` in the same attempt, is limited to 30 (option
    `max_doublings`), which corresponds to multiplying ``\sigma`` by ``2^{30}\approx10^9``. When the limit is
    exceeded, a proper block leaves ``C`` until the next accepted step (counted in `numerical_discards`), and, in
    block 0, the run stops with status `:stagnation`. In exact arithmetic, the test of Step 6 is satisfied after a
    finite number of doublings (Theorem 4.1 of the manuscript); in floating point, when the required decrease
    ``\alpha\epsilon^2/(16\sigma)`` falls below the rounding error of ``F``, the test may not be decided, and the
    limit prevents the method from doubling ``\sigma`` endlessly. The limit was not reached in any run of the
    experiments. The original code had no such limit (protocol `:original`, `max_doublings = typemax(Int)`).

## Rules for σ after an accepted step (Step 6)

| `sigma_rule` | update after an accepted step in block ``j`` with parameter ``\sigma`` | in the manuscript |
| :--- | :--- | :--- |
| `:per_block` (default) | ``\sigma_j = \max\{1, \sigma/\rho\}``, other blocks unchanged | rule (iii), used in the experiments, ``\rho = \sqrt2`` |
| `:global` | ``\sigma_\ell = \sigma`` for all ``\ell`` (nondecreasing) | rule (i), the scalar method [Amaral2026Flexible](@cite) |
| `:decrease` | ``\sigma_\ell = \max\{1, \sigma/\rho\}`` for all ``\ell`` | rule (ii) |
| `:reset` | ``\sigma_\ell = 1`` for all ``\ell`` | block-0-only variant with reset (S2.1) |

``\rho`` is `sigma_decrease` (default ``\sqrt2``), which must lie in ``(1, 2]``, the interval of the complexity
bounds of the manuscript; any other value is rejected. `use_blocks = false` gives the **block-0-only variant**:
every step is joint, with the same subproblem and the same test, which isolates the effect of the decomposition.

## Acceptance tests (`acceptance`)

- `:epsilon` (default): decrease ``\alpha\epsilon^2/(16\sigma)``, as in Algorithm 1;
- `:mixed`: ``\min\{\alpha\epsilon^2/(16\sigma), \alpha\|s\|^2\}``, the test of the scalar method;
- `:sigma`: ``\alpha\sigma\|s\|^2``, the alternative tests of the manuscript (Theorem 4.4); the floor of the rules
  becomes ``\max\{1, (\max\{1, B\}+\theta)/2\}``.

## Implementation options that do not change the method

| Option | Default | Effect |
| :--- | :--- | :--- |
| `reuse_gradients` | `true` | Step 7 assembles ``\nabla F(x^k)`` from the partial gradients of Step 3, computed at the same ``x^k``: same iterates, one equivalent gradient fewer per iteration in block 0. The original code recomputed it (`false`). |
| `max_doublings` | `30` | consecutive rejections of the same step; when exceeded, a proper block leaves ``C`` and block 0 stops with `:stagnation` (`numerical_discards`). The original code had no limit. Never reached in the experiments. |
| `numerical_safeguard` | `false` | removes a block when the decrease predicted by the linear model falls below the rounding error. |
| `difference_test` | `false` | tests ``F(x+s)-F(x)`` computed directly ([`BCDMO.objectives_delta`](@ref)). |
| `stationarity_norm` | `:max` | `:euclidean` replaces ``\|\cdot\|_\infty`` by ``\|\cdot\|_2`` in ``G_j``. |
| `measure_phases` | `false` | records the cost and time of the iterations that reach Step 7 (block 0). |

All the options are in [`BCDOptions`](@ref); the counters of a run, in [`BCDStats`](@ref).

## Parameters used in the experiments

``\alpha = 10^{-4}``, ``\theta = 1``, ``\sigma_0 = 1``, ``\epsilon = 10^{-2}`` (``10^{-3}`` in Table S1 and for
FF1), cyclic blocks, rule `:per_block` with ``\rho=\sqrt2``. The two protocols (original code and current defaults)
are described in [Pipeline](../experiments/pipeline.md#Methods-and-protocols).
