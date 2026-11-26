# ---------------------------------------------------------------------------
# Measure G_j(x) = min_{γ ∈ Δ^{r−1}} ‖ Σ_i γ_i ∇_(j) f_i(x) ‖_∞   (Definition 2.2)
#
# Input: V (n_j × r), columns ∇_(j) f_i(x). Output: (value, γ).
#   r = 1: maximum norm.
#   r = 2: golden-section search over t ∈ [0,1] (the function is convex).
#   r = 3: nested golden-section search over the triangle (the partial minimization
#          of a convex function is convex).
#   r ≥ 4: linear program (Remark 2.6), solved by HiGHS.
# ---------------------------------------------------------------------------

# With stationarity_norm = :euclidean (Remark 2.5, Euclidean variant), G_j = min_γ ‖Σ_i γ_i ∇_(j) f_i‖₂,
# computed by the same QP over the simplex used in the subproblem (qp_simplex): exactly for r ≤ 6,
# numerically (Clarabel) for r ≥ 7.
"""
    stationarity_measure(V; stationarity_norm=:max)

`(G_j(x), γ)` for `V = [∇_(j) f_1(x) ⋯ ∇_(j) f_r(x)]`: `G_j(x) = min_{γ ∈ Δ} ‖Σ_i γ_i ∇_(j) f_i(x)‖_∞`, by
golden-section search (`r = 2`), nested golden-section searches (`r = 3`) or a linear program (`r ≥ 4`); for
`r = 2, 3` the value is an upper bound. With `stationarity_norm = :euclidean`, the Euclidean norm.
"""
function stationarity_measure(V::AbstractMatrix{<:Real}; stationarity_norm::Symbol=:max)
    r = size(V, 2)
    if stationarity_norm === :euclidean
        γ = r == 1 ? [1.0] : qp_simplex(Symmetric(Matrix(V' * V)))
        return norm(V * γ), γ
    end
    stationarity_norm === :max || error("unknown norm: $stationarity_norm")
    if r == 1
        return norm(view(V, :, 1), Inf), [1.0]
    elseif r == 2
        return _measure_r2(view(V, :, 1), view(V, :, 2))
    elseif r == 3
        return _measure_r3(view(V, :, 1), view(V, :, 2), view(V, :, 3))
    else
        return _measure_lp(V)
    end
end

function _measure_r2(a, b)
    h(t) = maximum(abs(t * a[l] + (1 - t) * b[l]) for l in eachindex(a))
    ρ = (sqrt(5) - 1) / 2
    lo, hi = 0.0, 1.0
    t1 = hi - ρ * (hi - lo); h1 = h(t1)
    t2 = lo + ρ * (hi - lo); h2 = h(t2)
    for _ in 1:80
        if h1 <= h2
            hi = t2; t2 = t1; h2 = h1
            t1 = hi - ρ * (hi - lo); h1 = h(t1)
        else
            lo = t1; t1 = t2; h1 = h2
            t2 = lo + ρ * (hi - lo); h2 = h(t2)
        end
    end
    cands = [0.0, 1.0, (lo + hi) / 2]
    vals = h.(cands)
    k = argmin(vals)
    return vals[k], [cands[k], 1 - cands[k]]
end

"Minimize the convex function h on [lo, hi] by golden-section search; return (t, h(t))."
function _golden_section(h, lo, hi; iter::Int=60)
    ρ = (sqrt(5) - 1) / 2
    t1 = hi - ρ * (hi - lo); h1 = h(t1)
    t2 = lo + ρ * (hi - lo); h2 = h(t2)
    for _ in 1:iter
        if h1 <= h2
            hi = t2; t2 = t1; h2 = h1
            t1 = hi - ρ * (hi - lo); h1 = h(t1)
        else
            lo = t1; t1 = t2; h1 = h2
            t2 = lo + ρ * (hi - lo); h2 = h(t2)
        end
    end
    cands = [lo, hi, (lo + hi) / 2]
    vals = h.(cands)
    k = argmin(vals)
    return cands[k], vals[k]
end

function _measure_r3(a, b, c)
    h(s, t) = maximum(abs(s * a[l] + t * b[l] + (1 - s - t) * c[l]) for l in eachindex(a))
    inner(s) = _golden_section(t -> h(s, t), 0.0, 1.0 - s)[2]
    s, _ = _golden_section(inner, 0.0, 1.0)
    t, v = _golden_section(t -> h(s, t), 0.0, 1.0 - s)
    γ = max.([s, t, 1 - s - t], 0.0)
    return v, γ ./ sum(γ)
end

function _measure_lp(V)
    r = size(V, 2)
    model = Model(HiGHS.Optimizer)
    set_silent(model)
    @variable(model, γ[1:r] >= 0)
    @variable(model, t)
    @constraint(model, sum(γ) == 1)
    e = V * γ
    @constraint(model, e .<= t)
    @constraint(model, e .>= -t)
    @objective(model, Min, t)
    optimize!(model)
    γv = max.(value.(γ), 0.0)
    γv ./= sum(γv)
    return norm(V * γv, Inf), γv
end
