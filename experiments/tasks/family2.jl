# S1.5, Family 2: fraction of steps in block 0 as a function of the overlap ω. Algorithm 1 (per-block rule),
# 10 starting points drawn with seed 2 (not 3), ε = 1e-2, maxiter = 5e4, max_fevals = 1e6.
family2_tasks(; protocol=default_protocol()) =
    [mktask("family2|w=$ω", (kind=:linear_power, ω=ω, x0_seed=2), k, "blocks"; protocol, maxiter=50_000,
            max_fevals=1_000_000)
     for ω in (0.0, 0.05, 0.1, 0.25, 0.5, 0.75, 1.0) for k in 1:10]
tasks() = family2_tasks()
