# Pipeline

Each experiment is a list of **tasks**; a task is one run of a method, from one starting point, on one instance.
The runner (`runner.jl`) runs the tasks of a file in parallel processes and writes one CSV line per run; the
analyses read the CSV files and produce the tables and the figures. The analyses compute nothing beyond
statistics.

```
experiments/
  Project.toml, Manifest.toml   environment (BCDMO by path, Plots)
  common.jl      starting points, median and quartiles, CSV, provenance, mktask
  instances.jl   instances (kind = :synthetic, :real, :family1_r3, :linear_power, :ff1, :scalarized, ...)
  methods.jl     methods, protocols, run_method, RUN_FIELDS
  runner.jl      julia --project=experiments experiments/runner.jl <task> [w nw]
  tasks/         one file per experiment; each one defines tasks()
  indicator.jl   L/L̄ of the instances (and the local indicator)
  time_profile.jl  composition of the time (S1.4)
  analysis/      summaries.jl, tables.jl, profiles.jl and section5.jl (main text), supplement.jl,
                 validation.jl
  matrices.jl    dimensions of the real matrices and rows reached by each block
  run_all.sh     launch of the two sessions (taskset, one process per core)
  results/<task>/w<w>_<protocol>.csv    runs (one file per process)
  results/validation/    validation runs (protocol `:original`, `tasks/validation.jl`)
  results/indicator/     indicator.csv and indicator_local.csv (indicator.jl)
  results/matrices/      matrices.csv (matrices.jl)
  results/time_profile/  time_profile_<protocol>.csv (time_profile.jl)
  results/load/          machine load in each session (run_all.sh)
  logs/                  logs of run_all.sh (outside version control)
  tables/        LaTeX table bodies, figures, text report
```

## Instances

An instance is a `NamedTuple` (for example, `(kind=:real, name="Franz5", construction=:b, loss=:cauchy,
model=:hess)`); `instance(spec, k)` builds the problem once per process and returns `(P, blocks, x0)` with the
``k``-th starting point. The kinds and their fields are documented in the header of `instances.jl`:

| kind | instance |
| :--- | :--- |
| `:synthetic` | synthetic matrix of size ``n`` (table in [Test problems](../method/problems.md)), block scale ``c``, construction (a), (b) or `:different` |
| `:family1_r3` | Family 1, ``r = 3``, construction (b) of a ``300\times50`` matrix, ``p = (1.5; 1.7; 1.9)`` |
| `:real` | SuiteSparse matrix, construction (a) or (b), ``q = 10`` |
| `:linear_power` | Family 2 with overlap ``\omega`` |
| `:intro` | example of the introduction: ``f_i(x) = x_i + \|x\|^2/2``, ``n = 2``, blocks ``\{1\}`` and ``\{2\}``, ``x^0 = 0`` |
| `:ff1` | FF1 with ``n = 1000`` and starting points spread along the Pareto set |
| `:scalarized` | weighted sum of another instance, with the ``k``-th weight |
| `:conditioning` | ``A_1 = A_2``: synthetic with ``n = 1000`` (`base = :synthetic`, `normalize` normalizes the columns) or ``2000\times1000`` coupling matrix of density ``d`` with columns multiplied by ``10^{s u_c}`` (`base = :uniform`); used in `columns` |
| `:coupling`, `:gaussian` | coupling between blocks and dense Gaussian matrices; defined in `instances.jl`, not used in the current tasks |

Common fields: `p` (exponent of Family 1, default 1.5), `loss` (`:power`, `:cauchy`), `model` (`:linear`; `:hess`, common Hessian truncated to the blocks with
up to 2000 coordinates; `:hess_total`, up to 5000), `x0_seed`.

**Starting points.** ``x^0_k`` is the ``k``-th element of a sequence drawn with `MersenneTwister(3)`:
``x^0_k\sim N(0,I)``, divided componentwise by the block scales in the scaled synthetic matrices
(so that the scaled variables have comparable orders of magnitude). The ``k``-th point does not depend on how many
points are drawn, and all methods use the same points.

## Methods and protocols

`methods.jl` fixes all the parameters of all the methods (table in
[Compared methods](../method/steepest_descent.md)). Two protocols differ only in implementation details that
change counts, not the methods:

| | `:current` (package defaults) | `:original` (original code, `f57f7eb`) |
| :--- | :--- | :--- |
| `reuse_gradients` | `true` | `false` |
| `max_doublings` | 30 | no limit |
| FS-BB `memory` | 10 (``\min(k,10)+1`` values) | 9 (the last 10 values) |

The protocol of a task file comes from the environment variable `BCDMO_PROTOCOL` (default `current`; `tasks/validation.jl`
always uses `:original`); it is
part of the identifier of each run, so runs of the two protocols can share the same results
folder.

## Runner

```bash
BCDMO_PROTOCOL=original julia --project=experiments experiments/runner.jl rules 3 8
```

runs the tasks ``i`` of `tasks/rules.jl` with `mod1(i, 8) == 3` (process 3 of 8; the processes are numbered from 1 to 8) and appends the lines to
`results/rules/w3_original.csv` (suffix: the protocol of the tasks; `w3.csv` if the file mixes protocols). It can be resumed: tasks already written to the file are skipped. Each line has the
identifier, the task, the instance label, ``k``, method, protocol, ``\epsilon``, norm, the `RUN_FIELDS` fields of
[`BCDStats`](@ref) (status, iter, fevals, grad\_evals, matrix\_passes, block0\_steps, doublings, doublings\_step5,
numerical\_discards, max\_residual, the block 0 costs, Gfinal, σfinal), ``F`` at the final point, the time (minimum
over `reps` repetitions; the counts come from the first one), `reps` and the provenance (commit, with the suffix `+mod` if there were uncommitted changes to tracked files outside `experiments/results/`, Julia version, BLAS
threads, machine, processor, date). Before the first task, `warm_up()` compiles the methods.

## Analyses

```bash
julia --project=experiments experiments/analysis/tables.jl current      # tables of the main text
julia --project=experiments experiments/analysis/profiles.jl current    # performance profiles (Fig. 1)
julia --project=experiments experiments/analysis/section5.jl current    # numbers in the text of Section 5
julia --project=experiments experiments/analysis/supplement.jl current  # supplementary material
```

Argument: the protocol (`current` for the results of the manuscript). The labels of the tables and figures are in English. `summaries.jl` groups the runs of a
task by the identifier without the starting point and computes medians (mean of the two central values when the number is
even), quartiles (linear interpolation, type 7), the number of runs that converged and the largest residual; it writes
`results/<task>/summary_<protocol>.csv`. The medians include the runs that did not converge (marked with an
asterisk in the tables), unless stated otherwise. The tables are written as LaTeX bodies (between
`\midrule` and `\bottomrule`), with the numbers formatted as in the manuscript.
