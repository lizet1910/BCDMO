# tab:regras: rules (i), (ii), (iii) of Algorithm 1 and the variant with block 0 only, on Family 1
# (r = 2: construction (a), synthetic 200 × 50; r = 3: construction (b), 300 × 50, p = (1.5, 1.7, 1.9))
# and Family 2 (ω ∈ {0, 1}). 20 starting points, ε = 1e-2, maxiter = 2e5; time = minimum of 5 repetitions.
const RULES_INSTANCES = [
    ("family1_r2", (kind=:synthetic, n=50, c=0.0, construction=:a)),
    ("family1_r3", (kind=:family1_r3,)),
    ("family2_w0", (kind=:linear_power, ω=0.0)),
    ("family2_w1", (kind=:linear_power, ω=1.0)),
]
rules_tasks(; protocol=default_protocol(), points=1:20, reps=5) =
    [mktask("rules|$name", inst, k, m; protocol, maxiter=200_000, max_fevals=1_000_000, reps)
     for (name, inst) in RULES_INSTANCES for m in ("rule_i", "rule_ii", "blocks", "block0") for k in points]
tasks() = rules_tasks()
