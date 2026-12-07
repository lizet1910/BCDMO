# Validation against the original version

The original version of the experiments is the authors' code at commit `f57f7eb`, with the results in `original_results/`.
The pipeline was run again with the `:original` protocol (same gradient count and same FS-BB memory as the
original code) and compared with these CSV files: run by run when the original stored each run, by the
medians and metrics when it stored only the summary. The comparison is of counts (iterations, evaluations of ``F``,
equivalent gradients), of values of ``F`` and of metrics; times are not compared.

**Run.** `experiments/run_all.sh 3` (see [Running](../experiments/running.md)): commit `5c32eba`, Intel
i9-12900K, Julia 1.13.1, eight processes pinned to the performance cores, linear algebra on one thread; 5,180
runs and the 30 timed loops, all with the same provenance, with no modified files. Files:

| File | Content |
| :--- | :--- |
| `results/validation/w*_original.csv` | sample of the main text (578 runs, `tasks/validation.jl`) |
| `results/{real_eps3,fronts,sensitivity,acceptance,family2,cauchy_budget}/w*_original.csv` | tasks of the supplementary material (4,602 runs) |
| `results/time_profile/time_profile_original.csv` | timed loops of S1.4 |
| `results/validation/val_report.txt` | report of the main text (`analysis/validation.jl`) |
| `results/validation/sup_report.txt` | report of the supplementary material (`analysis/validation_supplement.jl`) |

The local indicator of S2.5 does not depend on the protocol and comes from the manuscript run (`results/indicator/`).

## Main text (578 runs)

Runs with iterations, evaluations of ``F`` and gradients equal to those of the original CSV:

| Group | Runs | Identical |
| :--- | ---: | ---: |
| Tab. 1 (`rules`) | 320 | 320 |
| real matrices, construction (a) (`real`: the two models, FS, FS-BB) | 106 | 106 |
| real matrices, construction (b), convex loss | 36 | 33 |
| real matrices, construction (b), Cauchy-type loss | 27 | 11 |
| synthetic with ``n = 50`` and ``n = 1000`` (`scales`; differences only with ``n = 1000``) | 64 | 60 |
| synthetic with ``n = 1000`` (`competitors`) | 16 | 4 |
| synthetic with ``n = 2000`` (`real`) | 9 | 3 |

## Supplementary material (4,602 runs)

| Comparison | Result |
| :--- | :--- |
| Tab. S1 (``\epsilon = 10^{-3}``), 900 runs | 733 identical: FS and the block-0-only variant in all 180; FS-BB in 154, first-order blocks in 82 and second-order blocks in 137 |
| Fig. S2, 300 runs | all identical, with the same final ``F`` |
| Tab. S2, F1–F3 and F6 (four methods) | identical: runs that converged, nondominated points, purity, ``\Gamma``, ``\Delta``, hypervolume, total gradients and ``F`` at each point |
| Tab. S2, F4 and F5 (Franz5, construction (b)) | same numbers of runs that converged and of nondominated points; total gradients within 1.2%, ``F`` within ``10^{-4}`` (relative) and purity within 0.03; identical for the weighted sum and, in F4, for the block-0-only variant |
| S1.2, the six instances that are not synthetic with ``n = 1000`` | identical medians |
| S1.2, synthetic with ``n = 1000`` | medians within 2.4% |
| S1.3 (12 groups) and S1.5 (7 values of ``\omega``) | identical medians |
| S1.4, timed loops | equal iterations on the real matrices (27 of 27) and different on the synthetic (3 of 3) |
| S2.5, local indicator (10 instances) | relative difference of at most ``4\cdot10^{-5}`` |
| Cauchy-type loss, 300 s per run (12 runs) | they end by time, except one (first-order blocks, point 2); the counts depend on the speed of the machine and are not compared |

## Where the counts differ

The differences appear in the synthetic matrices with ``n\ge1000``, in part of the runs in construction (b) and with
``\epsilon = 10^{-3}``, and in no run of Tab. 1, of the fronts F1–F3 and F6, or of the real matrices in construction (a)
with ``\epsilon = 10^{-2}``. These are cases in which a long run goes through many acceptance tests, and a rounding
difference in a sum can change the outcome of one test and, from then on, the whole run. The repository does not have
a run of the original code on the same machine, so it does not separate the effect of the machine from the effect of a
difference of implementation.
