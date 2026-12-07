# ---------------------------------------------------------------------------
# Comparison methods that update all variables: multiobjective steepest descent
# of Fliege and Svaiter [FS00] with backtracking Armijo line search.
#
#   d(x) = −Σ_i γ_i ∇f_i(x),  γ minimizes ‖Σ_i γ_i ∇f_i(x)‖² over the simplex.
#
# Two versions of the line search:
#   bb_step = false, memory = 0: t starts at 1 and the test is monotone,
#       f_i(x + t d) ≤ f_i(x) + c t ⟨∇f_i(x), d⟩  for every i  (original version);
#   bb_step = true, memory = M: t starts at the Barzilai–Borwein step
#       t_BB = ⟨s, s⟩/⟨s, y⟩, with s = x_k − x_{k−1} and y = (V_k − V_{k−1})γ_k,
#       truncated to [1e−10, 1e10] (t = 1 if ⟨s, y⟩ ≤ 0), and the test is the nonmonotone
#       max-type test of Mita, Fukuda and Yamashita (2019, Algorithm 3),
#       f_i(x + t d) ≤ max_{0≤l≤min(k,M)} f_i(x_{k−l}) + c t ⟨∇f_i(x), d⟩  for every i,
#       that is, over the last min(k, M) + 1 iterates (memory = 0 gives the monotone test).
#
# By the optimality of γ, ⟨∇f_i(x), d⟩ ≤ −‖d‖² < 0 for every i, so the line search
# terminates. The stopping criterion is the same as in Algorithm 1, G(x) ≤ ε.
# ---------------------------------------------------------------------------

"""
    steepest_descent(P, x0; ε = 1e-4, c_armijo = 1e-4, maxiter = 100_000, max_fevals = 1_000_000,
                     bb_step = false, memory = 0, time_limit = Inf, stationarity_norm = :max)

Multiobjective steepest descent of Fliege and Svaiter from `x0`: direction `d = −Σ_i γ_i ∇f_i(x)`,
with `γ` minimizing `‖Σ_i γ_i ∇f_i(x)‖²` over the simplex, and Armijo backtracking (halving `t`)
with constant `c_armijo`. The stopping test is the one of Algorithm 1, `G(x) ≤ ε`, with the norm
`stationarity_norm`.

- `bb_step = false`, `memory = 0` (original version): `t` starts at 1 and the test is monotone,
  `f_i(x + t d) ≤ f_i(x) + c t ⟨∇f_i(x), d⟩` for every `i`.
- `bb_step = true`: `t` starts at the Barzilai–Borwein step `⟨s, s⟩/⟨s, y⟩`, with `s = x_k − x_{k−1}`
  and `y = (V_k − V_{k−1})γ_k`, truncated to `[1e−10, 1e10]` (`t = 1` if `⟨s, y⟩ ≤ 0`).
- `memory = M`: nonmonotone max-type test of Mita, Fukuda and Yamashita (2019, Algorithm 3), with
  `max_{0≤l≤min(k,M)} f_i(x_{k−l})` in place of `f_i(x)`.

Return `(x, F(x), stats)`, with `stats::BCDStats`. In `stats`, `iter` counts the iterations
(each one with a full gradient), `fevals` the evaluations of F and `doublings`
the step reductions in the Armijo line search; `status` is `:min_step` when `t` falls below
`1e-20` without acceptance (rounding error only). The limits are tested at the start of each
iteration.
"""
function steepest_descent(P::AbstractMOProblem, x0::AbstractVector; ε::Real=1e-4, c_armijo::Real=1e-4,
                    maxiter::Int=100_000, max_fevals::Int=1_000_000,
                    bb_step::Bool=false, memory::Int=0, time_limit::Real=Inf, stationarity_norm::Symbol=:max)
    t0 = time()
    n = nvariables(P); r = nobjectives(P)
    @assert length(x0) == n && memory >= 0
    all_coords = collect(1:n)
    stats = BCDStats()
    x = Vector{Float64}(x0)
    Fx = objectives(P, x); stats.fevals = 1
    history = [copy(Fx)]                    # values of F at the last min(k, memory) + 1 iterates
    xprev = Float64[]; Vprev = zeros(0, 0)
    while true
        V = block_jacobian(P, x, all_coords); stats.grad_evals += 1
        G0, _ = stationarity_measure(V; stationarity_norm=stationarity_norm); stats.full_measure_evals += 1
        stats.Gfinal = G0
        if G0 <= ε
            stats.status = :converged
            break
        elseif stats.iter >= maxiter
            stats.status = :maxiter
            break
        elseif stats.fevals >= max_fevals
            stats.status = :max_fevals
            break
        elseif time() - t0 >= time_limit
            stats.status = :time_limit
            break
        end
        γ = r == 1 ? [1.0] : qp_simplex(Symmetric(Matrix(V' * V)))
        d = -(V * γ)
        slopes = V' * d                          # ⟨∇f_i(x), d⟩, all negative
        t = 1.0
        if bb_step && !isempty(xprev)
            s = x .- xprev
            y = (V .- Vprev) * γ
            sy = dot(s, y)
            t = sy > 0 ? clamp(dot(s, s) / sy, 1e-10, 1e10) : 1.0
        end
        Fref = reduce((a, b) -> max.(a, b), history)   # componentwise maximum
        accepted = false
        while t >= 1e-20
            xt = x .+ t .* d
            Ft = objectives(P, xt); stats.fevals += 1
            if all(Ft .<= Fref .+ c_armijo * t .* slopes)
                xprev = x; Vprev = V
                x = xt; Fx = Ft
                accepted = true
                break
            end
            t /= 2; stats.doublings += 1
        end
        if !accepted                            # only due to rounding error
            stats.status = :min_step
            break
        end
        push!(history, copy(Fx))
        length(history) > memory + 1 && popfirst!(history)
        stats.iter += 1
        stats.block0_steps += 1
    end
    stats.σfinal = NaN
    stats.elapsed = time() - t0
    return x, Fx, stats
end
