# ---------------------------------------------------------------------------
# Algorithm 1: main loop.
# ---------------------------------------------------------------------------

function _choose_block(active, last_block, q, selection, rng)
    if selection == :random
        return rand(rng, findall(active))
    end
    for d in 1:q
        j = mod1(last_block + d, q)
        active[j] && return j
    end
    error("no active block")
end

function _required_decrease(opts::BCDOptions, σ, s)
    ns2 = sum(abs2, s)
    if opts.acceptance == :mixed
        return min(opts.α * opts.ε^2 / (16σ), opts.α * ns2)
    elseif opts.acceptance == :epsilon
        return opts.α * opts.ε^2 / (16σ)
    elseif opts.acceptance == :sigma
        return opts.α * σ * ns2
    else
        error("unknown acceptance test: $(opts.acceptance)")
    end
end

# Step 5: check λ_min(B_{i,(j)} + 2σI) ≥ θ for every i. Without matrices, or with
# positive semidefinite matrices, 2σ ≥ θ suffices; otherwise, test whether
# B_{i,(j)} + (2σ − θ)I admits a Cholesky factorization.
_pd(B, σ, θ) = issuccess(cholesky(Symmetric(Matrix(B) + (2σ - θ) * I); check=false))
function _eigenvalue_ok(P, Bs, σ, θ)
    (Bs === nothing || curvature_psd(P)) && return 2σ >= θ
    Bs isa AbstractMatrix && return _pd(Bs, σ, θ)
    return all(_pd(B, σ, θ) for B in Bs)
end

"""
    bcdmo(P, x0, blocks; opts = BCDOptions())

Run Algorithm 1 from `x0` with the partition `blocks` of `1:n`, a `Vector{Vector{Int}}` (asserted to
partition `1:n`; `length(x0) == n` is also asserted). Return `(x, F(x), stats)`, with
`stats::BCDStats`.
"""
function bcdmo(P::AbstractMOProblem, x0::AbstractVector, blocks::Vector{Vector{Int}};
               opts::BCDOptions=BCDOptions())
    t0 = time()
    @assert opts.ε > 0
    rng = MersenneTwister(opts.seed)
    n = nvariables(P); q = length(blocks)
    @assert length(x0) == n
    @assert sort(reduce(vcat, blocks)) == collect(1:n) "the blocks must partition 1:n"

    @assert opts.σ0 >= 1 "Algorithm 1 requires σ0 ≥ 1"
    @assert 1 < opts.sigma_decrease <= 2 "sigma_decrease must lie in (1, 2]"
    # floor of the Step 6 rules: 1; the test with σ‖s‖² (Theorem 4.4) requires (B+θ)/2
    σmin = opts.acceptance == :sigma ? max(1.0, (max(1.0, curvature_bound(P)) + opts.θ) / 2) : 1.0
    σk = max(opts.σ0, σmin)
    σblock = fill(σk, q + 1)                         # used only by the per-block rule
    ε = opts.ε
    stats = BCDStats()

    passes_start = MATRIX_PASSES[]
    x = Vector{Float64}(x0)
    Fx = objectives(P, x); stats.fevals = 1
    opts.store_history && push!(stats.history, copy(Fx))
    all_coords = collect(1:n)
    active = trues(q)
    last_block = 0
    Vparc = Vector{Matrix{Float64}}(undef, q)        # partial gradients at x^k (reuse_gradients)

    while true
        if stats.iter >= opts.maxiter
            stats.status = :maxiter
            break
        elseif time() - t0 >= opts.time_limit
            stats.status = :time_limit
            break
        end
        fill!(active, opts.use_blocks)            # Step 1: C ← {1,…,q}
        n_active = opts.use_blocks ? q : 0
        accepted = false; stop = false
        step7 = false
        if opts.measure_phases
            g_it = stats.grad_evals; p_it = MATRIX_PASSES[]; f_it = stats.fevals; t_it = time()
        end
        while !accepted && !stop
            if n_active == 0                          # Step 7: stopping test with G_0
                step7 = true
                if opts.reuse_gradients && opts.use_blocks
                    V = zeros(n, nobjectives(P))
                    for l in 1:q
                        V[blocks[l], :] .= Vparc[l]
                    end
                else
                    V = block_jacobian(P, x, all_coords); stats.grad_evals += 1
                end
                G0, _ = stationarity_measure(V; stationarity_norm=opts.stationarity_norm); stats.full_measure_evals += 1
                stats.Gfinal = G0
                if G0 <= ε
                    stats.status = :converged
                    stop = true
                    break
                end
                j = 0; idx = all_coords
            else                                     # Steps 2 and 3: choose j ∈ C and test G_j
                j = _choose_block(active, last_block, q, opts.selection, rng)
                idx = blocks[j]
                V = block_jacobian(P, x, idx); stats.grad_evals += length(idx) / n
                opts.reuse_gradients && (Vparc[j] = Matrix{Float64}(V))
                Gj, _ = stationarity_measure(V; stationarity_norm=opts.stationarity_norm); stats.block_measure_evals += 1
                if Gj <= ε
                    active[j] = false; n_active -= 1
                    continue
                end
            end
            Bs = curvature_matrices(P, x, idx)
            σ = opts.sigma_rule == :per_block ? σblock[j+1] : σk   # Step 4
            discard = false
            rejections = 0
            while true                               # Steps 5 and 6: step and acceptance test
                if !_eigenvalue_ok(P, Bs, σ, opts.θ)   # Step 5: λ_min(B_{i,(j)} + 2σI) < θ for some i
                    σ *= 2; stats.doublings += 1; stats.doublings_step5 += 1
                    continue
                end
                sol = solve_subproblem(V, Bs, σ)
                if opts.numerical_safeguard &&
                   -maximum(V' * sol.s) < 64 * eps(Float64) * max(1.0, maximum(abs, Fx))
                    if j == 0
                        stats.status = :stagnation; stop = true
                    else
                        active[j] = false; n_active -= 1; stats.numerical_discards += 1; discard = true
                    end
                    break
                end
                xt = copy(x); xt[idx] .+= sol.s
                Ft = objectives_step(P, x, xt, idx, sol.s); stats.fevals += 1
                dec = _required_decrease(opts, σ, sol.s)
                if opts.difference_test ? all(objectives_delta(P, Ft, Fx) .<= -dec) : all(Ft .<= Fx .- dec)
                    x = xt; Fx = Ft
                    if opts.sigma_rule == :global
                        σk = σ
                    elseif opts.sigma_rule == :decrease
                        σk = max(σmin, σ / opts.sigma_decrease)
                    elseif opts.sigma_rule == :reset
                        σk = σmin
                    elseif opts.sigma_rule == :per_block
                        σblock[j+1] = max(σmin, σ / opts.sigma_decrease)
                    else
                        error("unknown sigma_rule: $(opts.sigma_rule)")
                    end
                    stats.iter += 1
                    stats.max_residual = max(stats.max_residual, sol.residual)
                    if j == 0
                        stats.block0_steps += 1
                    else
                        last_block = j
                    end
                    opts.store_history && push!(stats.history, copy(Fx))
                    accepted = true
                    break
                end
                σ *= 2; stats.doublings += 1; rejections += 1
                if rejections > opts.max_doublings
                    if j == 0
                        stats.status = :stagnation; stop = true
                    else
                        active[j] = false; n_active -= 1; stats.numerical_discards += 1; discard = true
                    end
                    break
                elseif stats.fevals >= opts.max_fevals
                    stats.status = :max_fevals
                    stop = true
                    break
                elseif time() - t0 >= opts.time_limit
                    stats.status = :time_limit
                    stop = true
                    break
                end
            end
            discard && continue
        end
        if opts.measure_phases && step7
            stats.iter_step7 += 1
            stats.grad_evals_block0 += stats.grad_evals - g_it; stats.matrix_passes_block0 += MATRIX_PASSES[] - p_it
            stats.fevals_block0 += stats.fevals - f_it; stats.elapsed_block0 += time() - t_it
        end
        stop && break
        if opts.verbose && stats.iter % 100 == 0
            @printf("iter %6d  σ = %.2e  F = %s\n", stats.iter, σk, string(round.(Fx, sigdigits=6)))
        end
    end
    if stats.status != :converged
        # G at the final point (not counted in grad_evals), to report interrupted runs
        stats.Gfinal = stationarity_measure(block_jacobian(P, x, all_coords); stationarity_norm=opts.stationarity_norm)[1]
    end
    stats.σfinal = opts.sigma_rule == :per_block ? maximum(σblock) : σk
    stats.elapsed = time() - t0
    stats.matrix_passes = MATRIX_PASSES[] - passes_start
    return copy(x), Fx, stats   # copy: x may be stored by reference in the problem cache
end
