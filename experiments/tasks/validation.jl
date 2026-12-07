# Validation of the pipeline (phase C3) against the per-run CSV files of the manuscript (original_results/),
# with protocol :original: a sample of each main-text task. Compared by analysis/validation.jl.
for f in ("rules", "scales", "competitors", "real", "nonconvex")
    include(joinpath(@__DIR__, f * ".jl"))
end
function tasks()
    p = :original
    T = NamedTuple[]
    append!(T, rules_tasks(; protocol=p, reps=1))
    append!(T, [t for t in scales_tasks(; protocol=p, points50=1:5, points1000=1:2, reps=1)])
    append!(T, [t for t in competitors_tasks(; protocol=p, points=1:2, extras=false) if t.instance.n == 1000])
    append!(T, [t for t in real_tasks(; protocol=p, points_real=1:2, points_synthetic=1:1)
                if !(t.instance.kind === :synthetic && t.method == "fs" && t.instance.c == 1.0)])
    append!(T, nonconvex_tasks(; protocol=p, points_real=1:1, losses=(:power,)))
    append!(T, [t for t in nonconvex_tasks(; protocol=p, points_real=1:1, losses=(:cauchy,))
                if t.instance.kind === :real && t.instance.model === :linear])
    return T
end
