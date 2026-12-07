# ---------------------------------------------------------------------------
# Algorithm 1: block coordinate descent with quadratic regularization for
# multiobjective optimization (BCDQR-MO).
# ---------------------------------------------------------------------------

"""
    BCDOptions(; kwargs...)

Options of [`bcdmo`](@ref). Step numbers refer to Algorithm 1 of the paper; defaults in parentheses.

- `α` (`1e-4`), `θ` (`1`), `ε` (`1e-4`), `σ0` (`1`): data of Algorithm 1; `ε` is the stationarity
  tolerance. `bcdmo` asserts `ε > 0` and `σ0 ≥ 1`; with `acceptance = :sigma`, a `σ0` below the floor
  of that test (below) is raised to it.
- `acceptance` (`:epsilon`): decrease required in Step 6. `:epsilon` (`αε²/(16σ)`, Algorithm 1),
  `:mixed` (`min(αε²/(16σ), α‖s‖²)`, Theorem 4.4(a), the test of the scalar method) or `:sigma`
  (`ασ‖s‖²`, Theorem 4.4(b)). Another value raises an error at the first trial step.
- `selection` (`:cyclic`): block order, `:cyclic` or `:random`; any other value gives `:cyclic`.
- `use_blocks` (`true`): `false` gives the variant that only uses block 0 (all variables).
- `sigma_rule` (`:per_block`): update of the regularization parameter after a step accepted with
  parameter `σ` in block `j` (Step 6):
  - `:per_block`: `σ_j = max(1, σ/sigma_decrease)`, other blocks unchanged (Theorem 4.3(b));
  - `:global`: single parameter, `σ_ℓ = σ` for every `ℓ`, as in the scalar method (Theorem 4.3(c));
  - `:decrease`: single parameter, `σ_ℓ = max(1, σ/sigma_decrease)` for every `ℓ` (Theorem 4.3(c));
  - `:reset`: single parameter reset to the floor, `σ_ℓ = 1` for every `ℓ` (Theorem 4.3(a);
    does not satisfy `σ_j ≥ σ/2`).
  With `acceptance = :sigma`, the floor 1 becomes `max{1, (max{1, B} + θ)/2}` (Theorem 4.4).
  Another value raises an error at the first accepted step.
- `sigma_decrease` (`√2`): reduction factor of `:per_block` and `:decrease`; must lie in `(1, 2]`
  (asserted for every `sigma_rule`), so that `σ_j ≥ σ/2` and the bounds of Theorem 4.3 hold.
- `maxiter` (`100_000`): outer iterations, tested at the start of each iteration (status `:maxiter`).
- `max_fevals` (`1_000_000`): evaluations of `F`; tested only after a step rejected in Step 6 (status
  `:max_fevals`), so a run in which every trial step is accepted is stopped by `maxiter` or
  `time_limit`.
- `time_limit` (`Inf`): seconds, tested at the start of each iteration and after each rejection
  (status `:time_limit`).
- `seed` (`1`): random number generator seed (used by `selection = :random`).
- `verbose`, `store_history` (`false`): progress printing every 100 iterations and history of `F`
  values.
- `measure_phases` (`false`): record, over the iterations that reach Step 7 (block 0, including the
  final one), the equivalent gradients, matrix passes, evaluations of `F` and time.
- `stationarity_norm`: norm in `G_j` and in the stopping test, `:max` (default) or `:euclidean`.
- `numerical_safeguard` (`false`): if the decrease predicted by the linear model,
  `−max_i⟨∇_(j)f_i, s⟩`, falls below `64·eps·max(1, max_i|f_i(x^k)|)`, the test of Step 6
  cannot be decided in floating point: a proper block leaves `C` (`numerical_discards`)
  and, in block 0, the run stops with status `:stagnation`.
- `reuse_gradients` (`true`): Step 7 assembles `∇F(x^k)` from the partial gradients of Step 3 (same
  `x^k`) instead of recomputing it: same iterates, one equivalent gradient fewer per
  iteration in block 0.
- `difference_test` (`false`): Step 6 tests `F(x+s) − F(x) ≤ −decrease` with the difference computed
  directly ([`objectives_delta`](@ref)) instead of `F(x+s) ≤ F(x) − decrease`, which rounds the
  difference at the scale of `|F|` (stalls with small `ε`).
- `max_doublings` (`30`): consecutive rejections in Step 6 for the same step; when exceeded, a proper
  block leaves `C` (`numerical_discards`) and, in block 0, the run stops with `:stagnation`.
"""
Base.@kwdef struct BCDOptions
    α::Float64 = 1e-4
    θ::Float64 = 1.0
    ε::Float64 = 1e-4
    σ0::Float64 = 1.0
    acceptance::Symbol = :epsilon
    selection::Symbol = :cyclic
    use_blocks::Bool = true
    sigma_rule::Symbol = :per_block
    sigma_decrease::Float64 = sqrt(2)
    maxiter::Int = 100_000
    max_fevals::Int = 1_000_000
    time_limit::Float64 = Inf
    seed::Int = 1
    verbose::Bool = false
    store_history::Bool = false
    measure_phases::Bool = false
    stationarity_norm::Symbol = :max
    numerical_safeguard::Bool = false
    reuse_gradients::Bool = true
    difference_test::Bool = false
    max_doublings::Int = 30
end

"""
    BCDStats

Counters of a run of [`bcdmo`](@ref) or [`steepest_descent`](@ref).

- `iter`: outer iterations (accepted steps); `block0_steps`: accepted steps in block 0.
- `fevals`: evaluations of `F`; `block_measure_evals`, `full_measure_evals`: computations of
  `G_j` (`j ≥ 1`) and of `G_0`.
- `doublings`: doublings of `σ` (Step 5 and rejections in Step 6); in `steepest_descent`, step
  reductions in the line search. `doublings_step5`: those made in Step 5 (`λ_min(B + 2σI) < θ`).
- `grad_evals`: equivalent full gradients, `Σ n_j / n`.
- `σfinal`: regularization parameter at the end: the single parameter, or, with
  `sigma_rule = :per_block`, the largest of the `q + 1` block parameters; `NaN` in `steepest_descent`.
- `Gfinal`: last `G_0` computed (at the final point if the run did not converge).
- `max_residual`: largest residual of condition (7) over the accepted steps.
- `status`: in `bcdmo`, `:converged`, `:maxiter`, `:max_fevals`, `:time_limit` or `:stagnation`;
  in `steepest_descent`, `:converged`, `:maxiter`, `:max_fevals`, `:time_limit` or `:min_step`.
- `elapsed`: seconds; `history`: values of `F` (`bcdmo` with `store_history`; empty in
  `steepest_descent`).
- With `measure_phases = true` (otherwise zero): `iter_step7` (iterations that reached Step 7:
  steps in block 0 plus the final iteration, if it reached Step 7), and over those iterations `grad_evals_block0`
  (tests of Step 3 plus Step 7), `matrix_passes_block0`, `fevals_block0`, `elapsed_block0`.
- `matrix_passes`: passes over the data matrices in the whole run of `bcdmo`
  ([`MATRIX_PASSES`](@ref)), including, when the run did not converge, the full gradient that gives
  `Gfinal`; zero in `steepest_descent`.
- `numerical_discards`: blocks removed from `C` by `numerical_safeguard` or `max_doublings`.
"""
mutable struct BCDStats
    iter::Int
    fevals::Int
    block_measure_evals::Int
    full_measure_evals::Int
    block0_steps::Int
    doublings::Int
    grad_evals::Float64
    σfinal::Float64
    Gfinal::Float64
    max_residual::Float64
    status::Symbol
    elapsed::Float64
    history::Vector{Vector{Float64}}
    doublings_step5::Int
    iter_step7::Int
    grad_evals_block0::Float64
    matrix_passes_block0::Float64
    fevals_block0::Int
    elapsed_block0::Float64
    matrix_passes::Float64
    numerical_discards::Int
end

BCDStats() = BCDStats(0, 0, 0, 0, 0, 0, 0.0, NaN, NaN, 0.0, :running, 0.0, Vector{Float64}[], 0,
                      0, 0.0, 0.0, 0, 0.0, 0.0, 0)
