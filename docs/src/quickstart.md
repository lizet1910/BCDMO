# Início rápido

```julia
using BCDMO, Random

# Família 1 com r = 2, construção (a): f_i(x) = (1/p)‖A x − b_i‖_p^p, p = 1,5
A = synthetic_matrix(200, 50; density=0.1, seed=1)
P = lp_regression_same_matrix(A, [1.5, 1.5]; seed=2)
blocks = consecutive_blocks(50, 5)                  # q = 10 blocos próprios
x0 = randn(MersenneTwister(3), 50)

x, Fx, stats = bcdmo(P, x0, blocks; opts=BCDOptions(ε=1e-2, maxiter=200_000))
stats.status, stats.iter, stats.grad_evals, stats.block0_steps
# grad_evals: gradientes equivalentes (um gradiente no bloco j conta n_j/n; ver Medidas de custo)

# os métodos comparados, com o mesmo teste de parada G(x) ≤ ε
x1, F1, s1 = bcdmo(P, x0, blocks; opts=BCDOptions(ε=1e-2, use_blocks=false, sigma_rule=:decrease))  # só bloco 0
x2, F2, s2 = steepest_descent(P, x0; ε=1e-2)                          # FS
x3, F3, s3 = steepest_descent(P, x0; ε=1e-2, bb_step=true, memory=10)  # FS-BB
```

Uma frente a partir de vários pontos iniciais:

```julia
X, F, stats_list = multistart(P, blocks, 100; opts=BCDOptions(ε=1e-2), seed=3, show_progress=false)
# show_progress=true (padrão) imprime uma linha por ponto inicial
F[:, nondominated(F)]
```

Para reproduzir uma tabela, ver [Execução](experiments/running.md).
