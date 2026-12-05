# Second measurement session (Sec. 5.1): repeats, with the same ids, every run whose time is compared in Sec. 5 —
# the tasks rules, competitors (with the variants of S2.1), real, nonconvex and columns — so that each run can be
# paired with the one of the first session.
for f in ("rules", "competitors", "real", "nonconvex", "columns")
    include(joinpath(@__DIR__, f * ".jl"))
end
timing_tasks(; protocol=default_protocol()) =
    vcat(rules_tasks(; protocol), competitors_tasks(; protocol), real_tasks(; protocol), nonconvex_tasks(; protocol),
         columns_tasks(; protocol))
tasks() = timing_tasks()
