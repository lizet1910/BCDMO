# Sec. 5.3: example of the Introduction (f_i(x) = x_i + ‖x‖²/2, n = 2, blocks {1} and {2}, x0 = 0) with Algorithm 1
# (per-block rule); ε = 1e-2, maxiter = 2e5, max_fevals = 1e6. Every accepted step is in block 0 when
# block0_steps = iter and numerical_discards = 0 (the proper blocks then leave C only in Step 3).
intro_tasks(; protocol=default_protocol()) =
    [mktask("intro", (kind=:intro,), 1, "blocks"; protocol, maxiter=200_000, max_fevals=1_000_000)]
tasks() = intro_tasks()
