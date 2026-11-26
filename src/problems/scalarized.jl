# ---------------------------------------------------------------------------
# Weighted-sum scalarization: f_w(x) = Σ_i w_i f_i(x), as a problem with r = 1.
# With r = 1, Algorithm 1 is the scalar block method of [A] (Remark 7.7).
# Uses the linear model (B = 0) and inherits the cache of the original problem.
# ---------------------------------------------------------------------------

"""
    Scalarized(P, w)

Weighted sum `Σ_i w_i f_i` of the problem `P` as a problem with one objective (linear model); with `r = 1`,
Algorithm 1 is the scalar block method.
"""
struct Scalarized{T<:AbstractMOProblem} <: AbstractMOProblem
    P::T
    w::Vector{Float64}
end

nobjectives(::Scalarized) = 1
nvariables(E::Scalarized) = nvariables(E.P)
objectives(E::Scalarized, x) = [dot(E.w, objectives(E.P, x))]
objectives_step(E::Scalarized, x, xt, idx, s) = [dot(E.w, objectives_step(E.P, x, xt, idx, s))]
objectives_delta(E::Scalarized, Ft, Fx) = E.P isa LpRegression ? [dot(E.w, E.P.cache.dt)] : Ft .- Fx
block_jacobian(E::Scalarized, x, idx) = reshape(block_jacobian(E.P, x, idx) * E.w, :, 1)
