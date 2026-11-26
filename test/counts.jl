# Regression of counters: exact counts and status; grad_evals and F up to rounding.
include(joinpath(@__DIR__, "count_cases.jl"))
include(joinpath(@__DIR__, "count_reference.jl"))

@testset "counters: $name" for (name, f) in count_cases()
    x, F, st = f()
    c, g, Fref = COUNT_REFERENCE[name]
    @test Tuple(getfield(st, k) for k in COUNT_FIELDS) == c
    @test st.grad_evals ≈ g rtol = 1e-12
    @test F ≈ Fref rtol = 1e-10
end
