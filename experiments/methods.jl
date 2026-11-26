# Methods compared in the experiments and all their parameters.
#
# Algorithm 1 (bcdmo): α = 1e-4, θ = 1, σ0 = 1, acceptance test with αε²/(16σ), cyclic selection,
# measure_phases = true (does not change iterates or counts). Variants:
#   "blocks"        proper blocks, per-block rule (iii): σ_j ← max(1, σ/√2)
#   "rule_i"        single σ, σ ← σ (rule (i))
#   "rule_ii"       single σ, σ ← max(1, σ/√2) (rule (ii))
#   "block0"        block 0 only, σ ← max(1, σ/√2)
#   "block0_rho2"   block 0 only, σ ← max(1, σ/2)
#   "block0_reset"  block 0 only, σ ← 1 after each accepted step
#   "blocks_rho2"   proper blocks, per-block rule with σ_j ← max(1, σ/2) (sensitivity, S1.2)
#   "blocks_mixed"  proper blocks, mixed acceptance test of [A] (S1.3)
#   "blocks_sigma"  proper blocks, acceptance test with σ‖s‖² of Theorem 7.6 (S1.3)
# Steepest descent of Fliege and Svaiter (steepest_descent): Armijo with c = 1e-4, t0 = 1, t ← t/2,
# t ≥ 1e-20, monotone ("fs"); "fsbb": Barzilai–Borwein initial step truncated to [1e-10, 1e10]
# (t = 1 if ⟨s, y⟩ ≤ 0) and nonmonotone max-type test of Mita, Fukuda and Yamashita (2019) with memory M.
#
# Protocols:
#   :current    defaults of the library: reuse_gradients = true, max_doublings = 30, FS-BB with M = 10
#               (reference over the last min(k, 10) + 1 values);
#   :published  code of the submitted manuscript (f57f7eb): Step 7 recomputes ∇F (reuse_gradients = false),
#               no limit of doublings, FS-BB with the last 10 values (M = 9 in the current convention).

const BCD_VARIANTS = Dict(
    "blocks"       => (; sigma_rule=:per_block),
    "rule_i"       => (; sigma_rule=:global),
    "rule_ii"      => (; sigma_rule=:decrease),
    "block0"       => (; sigma_rule=:decrease, use_blocks=false),
    "block0_rho2"  => (; sigma_rule=:decrease, sigma_decrease=2.0, use_blocks=false),
    "block0_reset" => (; sigma_rule=:reset, use_blocks=false),
    "blocks_rho2"  => (; sigma_rule=:per_block, sigma_decrease=2.0),
    "blocks_mixed" => (; sigma_rule=:per_block, acceptance=:mixed),
    "blocks_sigma" => (; sigma_rule=:per_block, acceptance=:sigma),
)

const PROTOCOLS = Dict(
    :current   => (; bcd=(; reuse_gradients=true, max_doublings=30), fsbb_memory=10),
    :published => (; bcd=(; reuse_gradients=false, max_doublings=typemax(Int)), fsbb_memory=9),
)

"Columns recorded for every run (in this order in the CSV files)."
const RUN_FIELDS = (:status, :iter, :fevals, :grad_evals, :matrix_passes, :block0_steps, :doublings,
                    :doublings_step5, :numerical_discards, :max_residual, :iter_step7, :grad_evals_block0,
                    :matrix_passes_block0, :fevals_block0, :elapsed_block0, :Gfinal, :σfinal)

"""
    run_method(method, P, blocks, x0; protocol, ε, stationarity_norm, maxiter, max_fevals, time_limit, reps)

Run `method` `reps` times from `x0`. Return (stats of the first run, F at its final point, minimum time);
for a weighted sum (`P isa Scalarized`), F is the vector of the r original objectives.
"""
function run_method(method, P, blocks, x0; protocol=:current, ε, stationarity_norm=:max, maxiter,
                    max_fevals, time_limit=Inf, reps=1)
    pr = PROTOCOLS[protocol]
    local first_stats, first_F
    tmin = Inf
    for rep in 1:reps
        BCDMO.MATRIX_PASSES[] = 0.0
        if haskey(BCD_VARIANTS, method)
            opts = BCDOptions(; ε=ε, stationarity_norm=stationarity_norm, maxiter=maxiter, max_fevals=max_fevals,
                              time_limit=time_limit, measure_phases=true, pr.bcd..., BCD_VARIANTS[method]...)
            x, F, st = bcdmo(P, x0, blocks; opts=opts)
            P isa Scalarized && (F = objectives(P.P, x))     # weighted sum: record the r objectives
        elseif method in ("fs", "fsbb")
            _, F, st = steepest_descent(P, x0; ε=ε, stationarity_norm=stationarity_norm, maxiter=maxiter,
                                        max_fevals=max_fevals, time_limit=time_limit, bb_step=(method == "fsbb"),
                                        memory=(method == "fsbb" ? pr.fsbb_memory : 0))
            st.matrix_passes = BCDMO.MATRIX_PASSES[]
        else
            error("unknown method: $method")
        end
        tmin = min(tmin, st.elapsed)
        rep == 1 && (first_stats = st; first_F = F)
    end
    return first_stats, first_F, tmin
end

"Compile the methods on a small problem, so that the time of the first task excludes compilation."
function warm_up()
    P = lp_regression_same_matrix(synthetic_matrix(60, 20; density=0.2, seed=1), [1.5, 1.5]; seed=2)
    Ph = lp_regression_same_matrix(synthetic_matrix(60, 20; density=0.2, seed=1), [1.5, 1.5]; seed=2,
                                   use_hessian=true, common_hessian=true, loss=:cauchy)
    bl = consecutive_blocks(20, 5); x0 = starting_points(20, 1, 1.0)[1]
    for Q in (P, Ph), m in ("blocks", "block0", "fs", "fsbb"), nm in (:max, :euclidean)
        run_method(m, Q, bl, x0; ε=1e-1, stationarity_norm=nm, maxiter=1000, max_fevals=10_000)
    end
    BCDMO.MATRIX_PASSES[] = 0.0
    return nothing
end
