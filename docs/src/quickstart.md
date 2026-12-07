# Quick start

```julia
using BCDMO, Random

# Family 1 with r = 2, construction (a): f_i(x) = (1/p)‖A x − b_i‖_p^p, p = 1.5
A = synthetic_matrix(200, 50; density=0.1, seed=1)
P = lp_regression_same_matrix(A, [1.5, 1.5]; seed=2)
blocks = consecutive_blocks(50, 5)                  # q = 10 proper blocks
x0 = randn(MersenneTwister(3), 50)

x, Fx, stats = bcdmo(P, x0, blocks; opts=BCDOptions(ε=1e-2, maxiter=200_000))
stats.status, stats.iter, stats.grad_evals, stats.block0_steps
# grad_evals: equivalent gradients (a gradient in block j counts n_j/n; see Cost measures)

# the compared methods, with the same stopping test G(x) ≤ ε
x1, F1, s1 = bcdmo(P, x0, blocks; opts=BCDOptions(ε=1e-2, use_blocks=false, sigma_rule=:decrease))  # block 0 only
x2, F2, s2 = steepest_descent(P, x0; ε=1e-2)                          # FS
x3, F3, s3 = steepest_descent(P, x0; ε=1e-2, bb_step=true, memory=10)  # FS-BB
```

A front from several starting points:

```julia
X, F, stats_list = multistart(P, blocks, 100; opts=BCDOptions(ε=1e-2), seed=3, show_progress=false)
# show_progress=true (default) prints one line per starting point
F[:, nondominated(F)]
```

To reproduce a table, see [Running](experiments/running.md).
