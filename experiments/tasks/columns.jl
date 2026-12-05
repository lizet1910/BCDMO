# Sec. 5.4 of the manuscript: where the advantage of the blocks with c = 0 comes from. Synthetic matrix with
# n = 1000 and c = 0 (synthetic_matrix(3000, 1000; density=0.005), blocks of 50) as it is and with normalized
# columns, and a dense matrix with columns of norm ≈ 1 (coupling matrix of density 1, m = 2000, 10 blocks of
# 100); A_1 = A_2, p = 1.5. Blocks, block 0 only, FS and FS-BB; 10 points, ε = 1e-2, maxiter = 2e5,
# max_fevals = 5e7, 1200 s per run.
function columns_tasks(; protocol=default_protocol(), points=1:10)
    T = NamedTuple[]
    instances = [("columns|synthetic|raw", (kind=:conditioning, base=:synthetic, d=0.0, s=0.0, normalize=false)),
                 ("columns|synthetic|normalized", (kind=:conditioning, base=:synthetic, d=0.0, s=0.0, normalize=true)),
                 ("columns|dense", (kind=:conditioning, base=:uniform, d=1.0, s=0.0, normalize=false))]
    for (prefix, inst) in instances, m in ("blocks", "block0", "fs", "fsbb"), k in points
        push!(T, mktask(prefix, inst, k, m; protocol, maxiter=200_000, max_fevals=50_000_000, time_limit=1200.0))
    end
    return T
end
tasks() = columns_tasks()
