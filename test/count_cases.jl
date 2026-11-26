# Small deterministic runs whose counters are compared, exactly, with test/count_reference.jl.
# Regenerate the reference only for an intended change of behaviour:
#   julia --project=. test/generate_counts.jl > test/count_reference.jl
# Cases with r ≥ 4 (measure by HiGHS) are left out: their counters may depend on the solver version.

const COUNT_FIELDS = (:iter, :fevals, :block_measure_evals, :full_measure_evals, :block0_steps,
                      :doublings, :doublings_step5, :numerical_discards, :status)

function count_cases()
    A0 = synthetic_matrix(200, 100; density=0.08, seed=1)
    blocks = consecutive_blocks(100, 10)
    A, scales = scale_blocks(A0, blocks, 1.0)
    x0 = randn(MersenneTwister(3), 100) ./ scales
    lp(; kw...) = lp_regression_same_matrix(A, [1.5, 1.7]; seed=2, kw...)
    base = (; ε=1e-2, maxiter=5_000)
    run(P, o; x=x0) = bcdmo(P, x, blocks; opts=BCDOptions(; base..., o...))
    return [
        "per_block"     => () -> run(lp(), (;)),
        "global"        => () -> run(lp(), (; sigma_rule=:global)),
        "decrease"      => () -> run(lp(), (; sigma_rule=:decrease)),
        "reset"         => () -> run(lp(), (; sigma_rule=:reset)),
        "block0"        => () -> run(lp(), (; use_blocks=false)),
        "euclidean"     => () -> run(lp(), (; stationarity_norm=:euclidean)),
        "mixed"         => () -> run(lp(), (; acceptance=:mixed)),
        "sigma"         => () -> run(lp(), (; acceptance=:sigma)),
        "random"        => () -> run(lp(), (; selection=:random, seed=7)),
        "safeguard"     => () -> run(lp(), (; numerical_safeguard=true, ε=1e-4)),
        "max_doublings" => () -> run(lp(), (; max_doublings=5, ε=1e-5)),
        "cauchy"        => () -> run(lp(; loss=:cauchy), (;)),
        "hessian"       => () -> run(lp(; use_hessian=true, hessian_max_size=20), (;)),
        "common_hess"   => () -> run(lp(; use_hessian=true, common_hessian=true, hessian_max_size=20), (;)),
        "r3"            => () -> run(lp_regression_split_rows(A, [1.5, 1.7, 1.9]; seed=2), (;)),
        "r3_euclidean"  => () -> run(lp_regression_split_rows(A, [1.5, 1.7, 1.9]; seed=2), (; stationarity_norm=:euclidean)),
        "linear_power"  => () -> run(linear_power_blocks(blocks, 2; p=1.5, overlap=0.1), (;); x=zeros(100)),
        "jos1"          => () -> run(JOS1(100), (;)),
        "scalarized"    => () -> run(Scalarized(lp(), [0.3, 0.7]), (;)),
        "fs"            => () -> steepest_descent(lp(), x0; ε=1e-2, maxiter=5_000),
        "fsbb"          => () -> steepest_descent(lp(), x0; ε=1e-2, maxiter=5_000, bb_step=true, memory=10),
        "fsbb_r3"       => () -> steepest_descent(lp_regression_split_rows(A, [1.5, 1.7, 1.9]; seed=2), x0;
                                                  ε=1e-2, maxiter=5_000, bb_step=true, memory=10),
    ]
end
