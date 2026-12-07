# Experiments of the main text

This page follows Section 5 of the manuscript (implementation and numerical experiments). For each table, figure or
number cited in the text, it gives the task that generates the runs, the instances, the methods and the analysis that produces the
result (files in `experiments/tables/`, suffix `_<protocol>`; labels in English). All results come
from the `:current` protocol.

Common configuration: ``\epsilon = 10^{-2}``, ``\alpha = 10^{-4}``, ``\theta = 1``, ``\sigma_0 = 1``, cyclic blocks,
per-block rule with ``\rho = \sqrt2``; Family 1 with ``r = 2`` and ``p_1 = p_2 = 1.5``, unless stated otherwise; medians
over the starting points, including the runs that did not reach the tolerance (asterisk in the tables).

Analyses:

| Script | Output |
| :--- | :--- |
| `analysis/tables.jl` | table bodies (`tab_rules`, `tab_synthetic`, `tab_cauchy`, and the tables of the section [Outside the main text](@ref fora-do-texto)) |
| `analysis/profiles.jl` | Fig. 1 (`pp_convex_grad`, `pp_convex_time`) and `profiles_<protocol>.txt`: fractions cited in the text and instances of the problems in which each method was the cheapest or was more than 4 times the best |
| `analysis/section5.jl` | `section5_<protocol>.txt`: provenance, machine load and status of all runs, and the numbers in the text that are not in the tables (example of the introduction, ratios between the rules, share of block 0, ratios between methods, column norms, dimensions of the real matrices, times in the two sessions, second order, 300 s runs) |
| `analysis/supplement.jl` | `supplement_<protocol>.txt`, with the comparison of the final points and the rejections in Step 6 with the Cauchy-type loss |

## 5.1 Implementation and compared methods

- Costs: equivalent gradients (`grad_evals`), passes over the matrix (`matrix_passes`) and time (`elapsed`); see
  [Cost measures](../method/costs.md).
- Time: eight simultaneous runs, each one pinned to a performance core (Intel i9-12900K) and with linear
  algebra on one thread; `warm_up()` compiles the methods before the first task. In Tab. 1, the time is the smallest of 5
  repetitions; in the others, that of one run.
- **Repetition in another session.** The task `timing` (2680 runs: all those of `rules`, `competitors`, `real`,
  `nonconvex` and `columns`) repeats, in a second session (`experiments/run_all.sh 2`), the runs whose times the text
  compares, with the same identifiers; it does not repeat `cauchy_budget` (nonconvex synthetic with ``c = 1``).
  `section5.jl` (block "Sec. 5.1, repetition") compares, run by run, iterations, evaluations of ``F`` and
  equivalent gradients and lists the runs that differ: only those with ``n = 5000``, ``c = 1`` stopped by the
  time limit in at least one of the sessions, whose counts depend on the speed of the run.
- **Provenance and status.** `section5.jl` prints, per task, the provenance of the runs (commit, Julia, BLAS
  threads, machine, processor, dates) and the count of each status (converged, iteration, evaluation or
  time limit, numerical discards), with the groups in which some run did not converge.
- **Criterion for the times.** A method is said to be faster than another when its median time is smaller in both
  sessions; otherwise, the times are close. `section5.jl` prints, for each comparison in the text, the relation
  and the ratios in the two sessions. The tables give the times of the first session.

## 5.2 Test problems

Instances in [Test problems](../method/problems.md); the matrix with normalized columns and the dense matrix are the
instance `:conditioning` (task `columns`, Section 5.4).

## 5.3 Use of block 0 and σ update rules

### Tab. 1 `tab:regras`

- **Example of the introduction**: task `intro` (instance `:intro`, ``f_i(x) = x_i + \|x\|^2/2``, ``n = 2``, blocks
  ``\{1\}`` and ``\{2\}``, ``x^0 = 0``; method `blocks`). `section5.jl`, block "Sec. 5.3, example of the Introduction": all accepted
  steps are in block 0 when `block0_steps = iter` and there are no numerical discards (the proper blocks only leave
  ``C`` in Step 3).

- Task `rules` (320 runs). Instances: Family 1 with ``r = 2`` (construction (a), ``200\times50``, density
  0.1, blocks of 5); Family 1 with ``r = 3`` (construction (b), ``300\times50``, ``p = (1.5; 1.7; 1.9)``);
  Family 2 with ``\omega = 0`` and ``\omega = 1``. 20 points; `maxiter` ``2\cdot10^5``; time = minimum of 5
  repetitions.
- Methods: `rule_i`, `rule_ii`, `blocks` (rule (iii)), `block0`.
- Columns: problem, rule, iterations, evaluations of ``F``, equivalent gradients, steps in block 0, time
  (`tab_rules`). Ratios between the rules and times in the two sessions: `section5.jl`, block "Sec. 5.3, rules".
- **Share of block 0** (text of the section): `section5.jl`, block "Sec. 5.3, share of block 0". For the block method with the
  per-block rule and the linear model, runs that reached the tolerance: medians, per instance, of the fraction of the
  accepted steps taken in block 0 and of the fractions of the gradients, of the passes and of the time spent in the block 0 phase
  (fields `block0_steps`, `grad_evals_block0`, `matrix_passes_block0`, `elapsed_block0`), in six sets
  (Tab. 1, synthetic with ``n = 50`` and with ``n\ge1000``, real matrices in constructions (a) and (b), Cauchy-type
  loss).

## 5.4 Methods that update all the variables

### Tab. 2 `tab:concorrentes`: synthetic matrices

- Task `competitors`: synthetic with ``n\in\{1000, 2000, 5000\}``, ``c\in\{0,1\}``, construction (a), 10 points;
  `maxiter` ``2\cdot10^5`` (``n = 1000``) or ``3\cdot10^5``, `max_fevals` ``5\cdot10^7``, 1200 s per run.
- Methods: `blocks`, `block0`, `fs`, `fsbb` (the variants `block0_rho2` and `block0_reset` of the same task go
  into Section S2.1 of the supplementary material).
- Columns: gradients and times of the four methods (`tab_synthetic`). Asterisk: some run stopped by time.
- Ratios cited in the text (gradients and passes relative to the best competitor, block-0-only variant) and time
  relations in the two sessions: `section5.jl`, block "Sec. 5.4, synthetic matrices".

### Column norms

- Task `columns` (120 runs, 10 points, limits of `competitors` with ``n = 1000``): the synthetic with
  ``n = 1000``, ``c = 0`` as it is and with normalized columns (instance `:conditioning` with
  `normalize = true`), and a dense ``2000\times1000`` matrix with columns of norm approximately 1 and 10 blocks of
  size 100 (`:conditioning` with `base = :uniform` and ``d = 1``), both with ``A_1 = A_2``; methods `blocks`, `block0`, `fs`, `fsbb`.
- Ratios cited in the text: `section5.jl`, block "Sec. 5.4, column norms".
- Variants of Section S2.1 (`block0_rho2`, `block0_reset`) against the block method and the block-0-only variant, in the
  two sessions: `section5.jl`, block "Sec. 5.4, synthetic matrices".

### Fig. 1 `fig:perfis-convexos`: performance profiles

- `analysis/profiles.jl`, set `convex`: 240 problems (instance, starting point), the nine real matrices in
  construction (a) with 20 points (task `real`) and the six synthetic matrices of Tab. 2 with 10 (task `competitors`);
  first-order methods `blocks`, `block0`, `fs`, `fsbb`; infinite cost if the run does not reach the
  tolerance. Profiles [Dolan2002Benchmarking](@cite) in equivalent gradients and in time
  (`pp_convex_grad`, `pp_convex_time`); the script prints the fraction of the problems in which each method was the
  cheapest, was within a factor 2 and within a factor 4 of the best, and reached the tolerance.

### Real matrices and second-order model

- Dimensions of the real matrices and fraction of the rows reached by each block in construction (a):
  `experiments/matrices.jl` (`results/matrices/matrices.csv`); summary in `section5.jl`, block "Sec. 5.4, real
  matrices (matrices.jl)".
- Task `real`: the nine SuiteSparse matrices, construction (a), 20 points; synthetic with ``n = 2000``,
  ``c\in\{0,1\}``, 10 points; `maxiter` ``3\cdot10^5``, `max_fevals` ``3\cdot10^6``. Methods: `blocks` with the
  models `:linear` and `:hess`; `block0` with `:linear` and `:hess_total` (not on Franz8, ``n = 7176 > 5000``, nor
  on the synthetic matrices); `fs`; `fsbb`.
- Text: gradients relative to the best competitor, fastest method in each session and, for the second-order
  model, gradient ratios and time relation with the linear model: `section5.jl`, block "Sec. 5.4, real
  matrices".

!!! note "Second-order model in block 0"
    With `:hess` (`hessian_max_size = 2000`), block 0 also uses the dense common Hessian when ``n\le2000``
    (ch7-8-b2, Franz7, synthetic with ``n = 2000``), as Section 5.5 of the manuscript states.

## 5.5 Tab. 3 `tab:naoconvexo`: nonconvex problems

- Task `nonconvex`: Cauchy-type loss in construction (b) of the nine real matrices (10 points) and of the synthetic with
  ``n = 2000``, ``c = 0`` (5 points); `maxiter` ``3\cdot10^5``, `max_fevals` ``3\cdot10^6``. The same task runs
  the real matrices with the convex loss (see [Outside the main text](@ref fora-do-texto)).
- Methods: `blocks` (`:linear`, `:hess`), `block0`, `fsbb`.
- Columns: gradients and times of the four methods and median of the doublings in Step 5 of the second-order blocks
  (`tab_cauchy`).
- Text:
  - gradients relative to the best of `block0` and `fsbb`, time relation with FS-BB in the two sessions, fastest
    method and second order: `section5.jl`, block "Sec. 5.5, Cauchy loss";
  - **"378 of the 380 comparisons"**: `supplement.jl` (block "Sec. 5.5, Cauchy"). For each starting point, the final
    values of ``F`` of the first- and second-order block methods are compared with those of the block-0-only
    variant and with those of FS-BB (four pairs, nine real matrices plus the synthetic one: ``4\times95 = 380``). The
    relative difference between two points is ``\max_i|a_i-b_i|/\min(a_i,b_i)``;
  - rejections in Step 6 per run: medians of `doublings − doublings_step5` (`supplement.jl`);
  - synthetic with ``c = 1``: task `cauchy_budget`, the four methods for 300 s from 3 points
    (`maxiter` ``10^8``, `max_fevals` ``10^9``); status and final ``G`` in `section5.jl` (block "Sec. 5.5, Cauchy loss,
    synthetic n = 2000, c = 1"); final ``G`` and ``F`` and dominance between the final points in `supplement.jl`
    (block "Sec. 5.5, Cauchy, synthetic c = 1"). These runs end by time, so their counts depend on the
    machine.

## 5.6 Summary

No new numbers: it summarizes the results of the previous sections.

## [Outside the main text](@id fora-do-texto)

The tables and figures below are still generated from the same runs, but they do not appear in Section 5
of the manuscript. Some of them go into the [supplementary material](supplementary.md).

| File | Content | Tasks |
| :--- | :--- | :--- |
| `tab_scales` | synthetic with ``n = 50`` and ``c\in\{0; 0.5; 1; 1.5\}`` and with ``n\ge1000``: ``L/\bar L``, gradients and time of the per-block rule, gradients of rule (ii), gradients and time of the block-0-only variant | `scales`, `competitors`, `indicator.jl` |
| `tab_competitors`, `tab_competitors-time` | synthetic with ``n\ge1000``: gradients and passes over the matrix of the four methods; times | `competitors` |
| `tab_grad`, `tab_time` | real matrices and synthetic with ``n = 2000``: ``L/\bar L``, gradients and times of blocks and of the block-0-only variant with the two models, FS and FS-BB | `real` |
| `tab_nonconvex`, `tab_nonconvex-time` | construction (b): gradients and times with the convex loss and with the Cauchy-type loss | `nonconvex` |
| `scatter_indicator_global` | ratio between the gradient medians (blocks / block 0 only) against ``L/\bar L`` | `scales`, `competitors`, `real`, `nonconvex`, `indicator.jl` |
| `pp_cauchy_grad`, `pp_cauchy_time` | performance profiles of the 95 problems with the Cauchy-type loss (set `cauchy` of `profiles.jl`) | `nonconvex` |
