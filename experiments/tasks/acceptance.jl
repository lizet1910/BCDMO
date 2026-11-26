# S1.3, acceptance tests of Step 6 with the per-block rule: the test with αε²/(16σ) of Algorithm 1
# ("blocks"), the mixed test of [A] ("blocks_mixed") and the test with σ‖s‖² of Theorem 7.6
# ("blocks_sigma"). The four problems of tab:regras, 20 points, ε = 1e-2, maxiter = 2e5, max_fevals = 1e6.
include(joinpath(@__DIR__, "rules.jl"))
acceptance_tasks(; protocol=default_protocol()) =
    [mktask("acceptance|$name", inst, k, m; protocol, maxiter=200_000, max_fevals=1_000_000)
     for (name, inst) in RULES_INSTANCES for m in ("blocks_mixed", "blocks", "blocks_sigma") for k in 1:20]
tasks() = acceptance_tasks()
