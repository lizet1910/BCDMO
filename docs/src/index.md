# BCDMO

Julia code for the manuscript

> Calderón, Ascona, Amaral and Souza, *A block coordinate descent method for nonconvex multiobjective
> optimization under Hölder continuity* (under review). Preprint on arXiv:
> [doi.org/10.48550/arXiv.2611.33441](https://doi.org/10.48550/arXiv.2611.33441).

The package implements Algorithm 1 of the manuscript (block coordinate descent with quadratic regularization, one
regularization parameter per block and a joint step in all the variables, "block 0"), the methods it is compared
with (the steepest descent method of Fliege and Svaiter [Fliege2000Steepest](@cite), monotone and with a
Barzilai–Borwein step and a nonmonotone line search), the test problems, and a pipeline that runs all the
experiments of the manuscript and of the supplementary material and produces the tables and figures.

## Motivation

In multiobjective optimization, we want to minimize several objectives ``f_1,\dots,f_r`` at the same time. In
general no point minimizes all of them, and the solution sought is a **Pareto-optimal** point: a point at which no
objective can decrease without another one increasing. Such problems arise, for example, when several learning
tasks share the same parameters [Sener2018MultiTask](@cite). Replacing the objectives by a weighted sum makes the
problem scalar, but the weights must be chosen in advance and, without convexity, some Pareto-optimal points cannot
be obtained this way [Das1997Closer](@cite). Multiobjective descent methods, such as the steepest descent method of
Fliege and Svaiter [Fliege2000Steepest](@cite), treat all the objectives together and need no weights: at each
iteration, they compute a direction that decreases all the objectives at the same time.

These methods update all the variables at every iteration, so the cost of an iteration grows with the dimension of
the problem. In scalar optimization, the classical way to reduce this cost is to update one block of variables at a
time [Tseng2001Convergence, Beck2013Convergence, Wright2015Coordinate](@cite); for convex problems, the complexity
of these methods is comparable to that of full-gradient methods, with much cheaper iterations
[Nesterov2012Efficiency](@cite). This literature has also grown without convexity and with gradients that are only
Hölder continuous, as in ``\ell_p`` regression with ``p\in(1,2)``
[Amaral2022Complexity, Amaral2026Flexible](@cite). In multiobjective optimization, block decomposition has been
little studied [Soriano2026Decision, Tran2026Stochastic](@cite), and we knew of no deterministic block method for
nonconvex problems that uses descent directions common to all the objectives, has complexity bounds, and stops only
at approximately Pareto-stationary points.

The extension is not immediate. With ``f_1(x)=x_1+\tfrac12\|x\|^2``, ``f_2(x)=x_2+\tfrac12\|x\|^2`` and the blocks
``\{x_1\}`` and ``\{x_2\}``, the point ``x=0`` is stationary in each block, but it is not Pareto-stationary, and
every step that changes a single coordinate increases some objective. The manuscript shows that this is not an
isolated case: no method that uses only proper blocks and does not increase any objective reaches, in general,
Pareto stationarity. Algorithm 1 resolves this with a step in all the variables, block 0, taken only when no proper
block can make progress; the stopping criterion uses the measure computed in all the variables, so the method stops
only at ``\epsilon``-Pareto-stationary points.

The experiments illustrate the theoretical results: they check how often and at what cost the block 0 step is
used, the effect of the rule with one parameter per block, on which problems block descent pays off compared with
methods that update all the variables, and the behavior of the method with second-order models, possibly
indefinite, on nonconvex problems.

## Contents

- [Installation](installation.md) and [Quick start](quickstart.md).
- Method: [Algorithm 1](method/algorithm.md), [stationarity measures and subproblem](method/subproblem.md),
  [compared methods](method/steepest_descent.md), [test problems](method/problems.md),
  [cost measures](method/costs.md).
- Experiments: [pipeline](experiments/pipeline.md) (instances, methods, protocols, runner, analyses),
  [running](experiments/running.md) (commands and cost), [main text](experiments/main_text.md) and
  [supplementary material](experiments/supplementary.md) (one section per table or figure).
- Results: [validation](results/validation.md) against the original code and data, and
  [tables and figures](results/tables.md).
- [API reference](api.md).

## Repository layout

| Path | Contents |
| ---: | :--- |
| `src/` | The package: Algorithm 1 (`bcd.jl`, `options.jl`), measures (`measure.jl`), subproblem (`subproblem.jl`), steepest descent (`steepest_descent.jl`), multiple starting points and fronts (`pareto.jl`), metrics (`metrics.jl`), test problems (`problems/`). |
| `test/` | Unit tests and regression tests of exact counts (`Pkg.test()`). |
| `experiments/` | Experiment pipeline: own environment, instances, methods, runner, task files, analyses, results of the manuscript run and of the validation. |
| `docs/` | This documentation. |
| `original_results/` | CSV files of the original version of the experiments (commit `f57f7eb`), used in the [validation](results/validation.md); file names, columns and labels are kept as the original code wrote them (in Portuguese). |
