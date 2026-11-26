# L/L̄ (block_lipschitz_ratio) of the instances of the tables: synthetic matrices (scaled A) and real
# matrices, construction (a) (A) and (b) (mean over the row groups A_1, A_2). Output:
# experiments/results/indicator/indicator.csv with columns key, value.
#
# With the argument `local` (S2.5), also the local indicator: L/L̄ of W(x)^{1/2}A_i, with
# W(x) = diag(|ϱ''((A_i x − b_i)_l)| truncated at 1) (weights of the truncated Hessian of f_i), mean over the
# objectives, at the first starting point and at the final point of one run of Algorithm 1 (first order,
# ε = 1e-2, maxiter = 3e5), for the convex loss in constructions (a) and (b) and for the Cauchy loss in (b);
# nine real matrices and the synthetic matrix n = 2000, c = 0. Output: indicator_local.csv.
#
#   julia --project=experiments experiments/indicator.jl [local]

include(joinpath(@__DIR__, "common.jl"))
include(joinpath(@__DIR__, "instances.jl"))

"Mean over the objectives of L/L̄ of W(x)^{1/2}A_i (of A_i if x === nothing)."
function mean_indicator(P::LpRegression, x, blocks)
    v = 0.0
    for i in 1:nobjectives(P)
        Ai = P.A[i]
        if x !== nothing
            w = abs.(BCDMO._hessian_weight.(Ai * x .- P.b[i], P.p[i], 1.0, P.loss))
            Ai = Diagonal(sqrt.(w)) * Ai
        end
        v += block_lipschitz_ratio(Ai, blocks)
    end
    return v / nobjectives(P)
end

function local_indicator()
    header = ["instance", "global_a", "global_b", "local_a_x0", "local_a_final", "local_b_x0", "local_b_final",
              "local_cauchy_x0", "local_cauchy_final"]
    rows = Any[]
    specs = Any[[(name, (kind=:real, name=name)) for name in REAL_NAMES]; [("synthetic", (kind=:synthetic, n=2000, c=0.0))]]
    opts = BCDOptions(ε=1e-2, maxiter=300_000)
    for (name, base) in specs
        Pa, blocks, x0 = instance((; base..., construction=:a), 1)
        Pb, _, _ = instance((; base..., construction=:b), 1)
        Pc, _, _ = instance((; base..., construction=:b, loss=:cauchy), 1)
        xa = bcdmo(Pa, x0, blocks; opts=opts)[1]; xb = bcdmo(Pb, x0, blocks; opts=opts)[1]
        xc = bcdmo(Pc, x0, blocks; opts=opts)[1]
        push!(rows, Any[name, block_lipschitz_ratio(Pa.A[1], blocks), mean_indicator(Pb, nothing, blocks),
                        mean_indicator(Pa, x0, blocks), mean_indicator(Pa, xa, blocks),
                        mean_indicator(Pb, x0, blocks), mean_indicator(Pb, xb, blocks),
                        mean_indicator(Pc, x0, blocks), mean_indicator(Pc, xc, blocks)])
        println(rows[end])
        write_csv(joinpath(RESULTS, "indicator", "indicator_local.csv"), header, rows)
    end
end

function main()
    rows = Any[]
    for (n, cs) in ((50, (0.0, 0.5, 1.0, 1.5)), (1000, (0.0, 1.0)), (2000, (0.0, 1.0)), (5000, (0.0, 1.0))), c in cs
        P, blocks, _, _ = build((kind=:synthetic, n=n, c=c, construction=:a))
        push!(rows, ["synthetic|n=$n|c=$c", block_lipschitz_ratio(P.A[1], blocks)])
        println(rows[end])
    end
    for name in REAL_NAMES
        A = real_matrix(name); blocks = consecutive_blocks(size(A, 2), cld(size(A, 2), 10))
        push!(rows, ["real|$name|a", block_lipschitz_ratio(A, blocks)])
        Pb = lp_regression_split_rows(A, [1.5, 1.5]; seed=2)
        push!(rows, ["real|$name|b", sum(block_lipschitz_ratio(Ai, blocks) for Ai in Pb.A) / 2])
        println(rows[end-1:end])
    end
    Pb = lp_regression_split_rows(build((kind=:synthetic, n=2000, c=0.0, construction=:a))[1].A[1], [1.5, 1.5]; seed=2)
    push!(rows, ["synthetic|n=2000|c=0.0|b", sum(block_lipschitz_ratio(Ai, consecutive_blocks(2000, 100)) for Ai in Pb.A) / 2])
    write_csv(joinpath(RESULTS, "indicator", "indicator.csv"), ["key", "value"], rows)
end
"local" in ARGS ? local_indicator() : main()
