# ---------------------------------------------------------------------------
# Block subproblem (Section 3.1):
#   min_z max_i φ_i(z),  φ_i(z) = ⟨g_i, z⟩ + ½⟨B_i z, z⟩ + σ‖z‖²
#
# V (n_j × r) has columns g_i = ∇_(j) f_i(x^k). Bs can be
#   nothing         → B_i = 0 (linear model)
#   a matrix        → common B_i = B (Remark 3.1(i): quadratic dual in γ)
#   vector of matrices → one B_i per objective: dual method for r ≤ 6 (_qcqp_dual), and the
#                        quadratically constrained problem solved by Clarabel for r ≥ 7
# ---------------------------------------------------------------------------

struct SubproblemSolution
    s::Vector{Float64}
    γ::Vector{Float64}
    residual::Float64   # ‖Σ_i γ_i ∇φ_i(s)‖  (condition (7) of Definition 3.1)
    φmax::Float64      # max_i φ_i(s)       (condition (6): must be ≤ 0)
end

_Bmul(::Nothing, i, s) = zero(s)
_Bmul(B::AbstractMatrix, i, s) = B * s
_Bmul(Bs::AbstractVector, i, s) = Bs[i] * s

"""
    solve_subproblem(V, Bs, σ)

Minimizer of `max_i φ_i(z)`, `φ_i(z) = ⟨g_i, z⟩ + ½⟨B_i z, z⟩ + σ‖z‖²`, with `g_i` the columns of `V` and
`Bs` equal to `nothing` (`B_i = 0`), a common matrix, or a vector with one matrix per objective. Each
`B_i + 2σI` must be positive definite (otherwise the Cholesky factorization throws), as Step 5 ensures.

- `nothing` or a common matrix: `γ` from [`BCDMO.qp_simplex`](@ref) (exact for `r ≤ 6`, Clarabel for `r ≥ 7`)
  and `s = −(B + 2σI)⁻¹ V γ`.
- One matrix per objective: dual method for `r ≤ 6` (bisection for `r = 2`, Newton on the simplex with at
  most 100 iterations for `3 ≤ r ≤ 6`); Clarabel for `r ≥ 7`.

Returns a `SubproblemSolution` with fields `s`, `γ`, `residual` and `φmax`: the step, the multipliers,
the residual of condition (7) and `max_i φ_i(s)` (condition (6) requires `φmax ≤ 0`).
"""
function solve_subproblem(V::AbstractMatrix{<:Real}, Bs, σ::Real)
    r = size(V, 2)
    if Bs === nothing
        γ = r == 1 ? [1.0] : qp_simplex(Symmetric(Matrix(V' * V)))
        s = -(V * γ) ./ (2σ)
    elseif Bs isa AbstractMatrix
        C = cholesky(Symmetric(Matrix(Bs) + 2σ * I))   # fails if not positive definite
        W = C \ Matrix(V)
        γ = r == 1 ? [1.0] : qp_simplex(Symmetric(Matrix(V' * W)))
        s = -(W * γ)
    else
        s, γ = _qcqp(V, Bs, σ)
    end
    # check of the conditions of an acceptable pair
    gradΣ = zeros(length(s))
    φmax = -Inf
    for i in 1:r
        Bs_i = _Bmul(Bs, i, s)
        gradΣ .+= γ[i] .* (view(V, :, i) .+ Bs_i .+ 2σ .* s)
        φmax = max(φmax, dot(view(V, :, i), s) + 0.5 * dot(s, Bs_i) + σ * dot(s, s))
    end
    return SubproblemSolution(s, γ, norm(gradΣ), φmax)
end

"""Return the minimizer `γ` of ½ γ'Mγ over the simplex: closed-form formula for r = 2, exact
enumeration of the faces of the simplex for r = 1 and 3 ≤ r ≤ 6, and Clarabel for r ≥ 7."""
function qp_simplex(M::AbstractMatrix)
    r = size(M, 1)
    if r == 2
        a = M[1, 1] - 2 * M[1, 2] + M[2, 2]
        q(t) = 0.5 * (M[1, 1] * t^2 + 2 * M[1, 2] * t * (1 - t) + M[2, 2] * (1 - t)^2)
        t = a > 0 ? clamp((M[2, 2] - M[1, 2]) / a, 0.0, 1.0) : (q(0.0) <= q(1.0) ? 0.0 : 1.0)
        return [t, 1 - t]
    elseif r <= 6
        return _qp_simplex_faces(M)
    end
    model = Model(Clarabel.Optimizer)
    set_silent(model)
    @variable(model, γ[1:r] >= 0)
    @constraint(model, sum(γ) == 1)
    @objective(model, Min, 0.5 * sum(M[i, l] * γ[i] * γ[l] for i in 1:r, l in 1:r))
    optimize!(model)
    γv = max.(value.(γ), 0.0)
    return γv ./ sum(γv)
end

_qcqp(V, Bs, σ) = size(V, 2) <= 6 ? _qcqp_dual(V, Bs, σ) : _qcqp_clarabel(V, Bs, σ)

# Exact dual method. With H_i = B_i + 2σI positive definite (Step 5), for γ in the simplex the
# minimizer of Σ_i γ_i φ_i is s(γ) = −(Σ_i γ_i H_i)⁻¹ Σ_i γ_i g_i; the dual function
# d(γ) = min_z Σ_i γ_i φ_i(z) is concave, with ∂d/∂γ_i = φ_i(s(γ)) and
# ∂²d/∂γ_i∂γ_l = −(g_i + H_i s)ᵀ H̄⁻¹ (g_l + H_l s), H̄ = Σ_i γ_i H_i. The step is s(γ*) for a maximizer γ*.
# Clarabel with its default (absolute) tolerances returned, for large σ, points with φ_max > 0
# (condition (6) violated), which made Step 6 reject the step and double σ repeatedly.
function _dual_point(V, Hs, γ)
    C = cholesky(Symmetric(sum(γ[i] .* Hs[i] for i in eachindex(γ))))
    s = -(C \ (V * γ))
    φ = [dot(view(V, :, i), s) + 0.5 * dot(s, Hs[i] * s) for i in eachindex(γ)]
    return s, φ, C
end

function _qcqp_dual(V, Bs, σ)
    r = size(V, 2)
    Hs = [Matrix(Symmetric(Bs[i] + 2σ * I)) for i in 1:r]
    r == 1 && return _dual_point(V, Hs, [1.0])[1], [1.0]
    if r == 2
        # d'(t) = φ_1(s) − φ_2(s) along γ = (t, 1 − t) is nonincreasing: bisection on [0, 1]
        f(t) = (p = _dual_point(V, Hs, [t, 1 - t]); (p[2][1] - p[2][2], p[1]))
        d0, s0 = f(0.0); d0 <= 0 && return s0, [0.0, 1.0]
        d1, s1 = f(1.0); d1 >= 0 && return s1, [1.0, 0.0]
        lo, hi = 0.0, 1.0
        for _ in 1:60
            mid = (lo + hi) / 2
            f(mid)[1] > 0 ? (lo = mid) : (hi = mid)
            hi - lo <= 4eps() && break
        end
        t = (lo + hi) / 2
        return f(t)[2], [t, 1 - t]
    end
    # 3 ≤ r ≤ 6: Newton method on the simplex (maximize d), with backtracking
    γ = fill(1 / r, r)
    dval(γ) = dot(γ, _dual_point(V, Hs, γ)[2])
    for _ in 1:100
        s, φ, C = _dual_point(V, Hs, γ)
        J = reduce(hcat, [view(V, :, i) .+ Hs[i] * s for i in 1:r])
        M = Symmetric(J' * (C \ J))
        # Newton step: max over γ' ∈ Δ of φ'(γ' − γ) − ½(γ' − γ)'M(γ' − γ), that is, min ½γ''Mγ' − q'γ'
        # with q = φ + Mγ; on the simplex, q'γ' = γ''(½(1q' + q1'))γ', a QP of the form of qp_simplex
        q = φ .+ M * γ
        Δ = _qp_simplex_faces(Symmetric(Matrix(M) .- (ones(r) * q' .+ q * ones(r)'))) .- γ
        slope = dot(φ, Δ)
        slope <= 1e-15 * max(1.0, abs(dot(γ, φ))) && break
        d0 = dot(γ, φ); τ = 1.0
        while τ > 1e-12 && dval(γ .+ τ .* Δ) < d0 + 1e-4 * τ * slope
            τ /= 2
        end
        γ = max.(γ .+ τ .* Δ, 0.0); γ ./= sum(γ)
    end
    return _dual_point(V, Hs, γ)[1], γ
end

function _qcqp_clarabel(V, Bs, σ)
    nj, r = size(V)
    model = Model(Clarabel.Optimizer)
    set_silent(model)
    @variable(model, z[1:nj])
    @variable(model, t)
    cons = [begin
                H = Matrix(Symmetric(Bs[i] + 2σ * I))
                @constraint(model, sum(V[l, i] * z[l] for l in 1:nj) + 0.5 * (z' * H * z) <= t)
            end for i in 1:r]
    @objective(model, Min, t)
    optimize!(model)
    s = value.(z)
    γ = max.(-dual.(cons), 0.0)
    γ = sum(γ) > 0 ? γ ./ sum(γ) : fill(1 / r, r)
    return s, γ
end

# For each face S of the simplex, solve the KKT system of min ½γ_S'M_SSγ_S subject to
# Σγ_S = 1; among the solutions with γ_S ≥ 0, choose the one with the smallest value. The vertices
# are always feasible, so there is at least one candidate.
function _qp_simplex_faces(M::AbstractMatrix)
    r = size(M, 1)
    best_v = Inf
    best_γ = zeros(r)
    for mask in 1:(2^r - 1)
        S = [i for i in 1:r if (mask >> (i - 1)) & 1 == 1]
        k = length(S)
        K = zeros(k + 1, k + 1)
        K[1:k, 1:k] = M[S, S]
        K[1:k, k+1] .= 1.0
        K[k+1, 1:k] .= 1.0
        rhs = vcat(zeros(k), 1.0)
        sol = try
            K \ rhs
        catch
            continue
        end
        (all(isfinite, sol) && norm(K * sol - rhs) <= 1e-9 * (1 + norm(K))) || continue
        γS = sol[1:k]
        minimum(γS) >= -1e-12 || continue
        γ = zeros(r)
        γ[S] = max.(γS, 0.0)
        γ ./= sum(γ)
        v = 0.5 * dot(γ, M * γ)
        if v < best_v
            best_v = v
            best_γ = γ
        end
    end
    return best_γ
end
