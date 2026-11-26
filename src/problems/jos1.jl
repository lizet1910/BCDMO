# ---------------------------------------------------------------------------
# Family 3: JOS1, f_1 = ‖x‖²/n, f_2 = ‖x − 2·1‖²/n  (Lipschitz case, β = 1)
# ---------------------------------------------------------------------------

"""
    JOS1(n)

`f_1(x) = ‖x‖²/n`, `f_2(x) = ‖x − 2·1‖²/n` (Lipschitz gradients).
"""
struct JOS1 <: AbstractMOProblem
    n::Int
end

nobjectives(::JOS1) = 2
nvariables(P::JOS1) = P.n
objectives(P::JOS1, x) = [sum(abs2, x) / P.n, sum(abs2, x .- 2) / P.n]
block_jacobian(P::JOS1, x, idx) = hcat(2 .* x[idx] ./ P.n, 2 .* (x[idx] .- 2) ./ P.n)
