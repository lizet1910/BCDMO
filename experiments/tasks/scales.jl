# tab:escalas, n = 50: synthetic matrices with block scales 10^(c(j−1)/(q−1)), c ∈ {0, 0.5, 1, 1.5},
# per-block rule, rule (ii) and block 0 only; 20 points, maxiter = 2e5, time = minimum of 5 repetitions.
# Rule (ii) with n = 1000, c ∈ {0, 1}: 10 points, one repetition. The columns with n ≥ 1000 of the
# per-block rule and of block 0 only come from the task `competitors`; L/L̄ from `indicator`.
function scales_tasks(; protocol=default_protocol(), points50=1:20, points1000=1:10, reps=5)
    T = NamedTuple[]
    for c in (0.0, 0.5, 1.0, 1.5), m in ("blocks", "rule_ii", "block0"), k in points50
        push!(T, mktask("scales|n=50|c=$c", (kind=:synthetic, n=50, c=c, construction=:a), k, m; protocol,
                        maxiter=200_000, max_fevals=1_000_000, reps))
    end
    for c in (0.0, 1.0), k in points1000
        push!(T, mktask("scales|n=1000|c=$c", (kind=:synthetic, n=1000, c=c, construction=:a), k, "rule_ii"; protocol,
                        maxiter=200_000, max_fevals=1_000_000))
    end
    return T
end
tasks() = scales_tasks()
