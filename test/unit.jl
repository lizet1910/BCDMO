# Unit tests: stationarity measure, simplex QP, block subproblem, acceptance test,
# residual cache of LpRegression, problem derivatives, invariants of Algorithm 1 and of
# the steepest descent, Pareto filter and metrics.

# KKT conditions of min ½γ'Mγ over the simplex: (Mγ)_i ≥ γ'Mγ for every i.
_kkt_gap(M, γ) = dot(γ, M * γ) - minimum(M * γ)

# Direct (cache-free) values and gradients of LpRegression.
_ρ(t, p, loss) = loss === :power ? abs(t)^p / p : log1p(abs(t)^p)
_ρ′(t, p, loss) = loss === :power ? sign(t) * abs(t)^(p - 1) : p * sign(t) * abs(t)^(p - 1) / (1 + abs(t)^p)
_F(P, x) = [sum(_ρ.(P.A[i] * x .- P.b[i], P.p[i], P.loss)) for i in 1:length(P.A)]
_J(P, x) = reduce(hcat, [P.A[i]' * _ρ′.(P.A[i] * x .- P.b[i], P.p[i], P.loss) for i in 1:length(P.A)])

# Central finite-difference Jacobian (n × r), for problems without cache.
function _fd_jacobian(P, x; h=1e-6)
    n = length(x)
    reduce(vcat, [begin
                      e = zeros(n); e[l] = h
                      ((objectives(P, x .+ e) .- objectives(P, x .- e)) ./ (2h))'
                  end for l in 1:n])
end

@testset "stationarity_measure" begin
    rng = MersenneTwister(11)
    for r in 1:5, _ in 1:3
        V = randn(rng, 20, r)
        G, γ = stationarity_measure(V)
        @test all(γ .>= 0) && sum(γ) ≈ 1
        @test G ≈ norm(V * γ, Inf) atol = 1e-12
        @test G <= minimum(norm(V[:, i], Inf) for i in 1:r) + 1e-7
        if r in (2, 3)                    # golden-section search against the linear program
            @test G ≈ BCDMO._measure_lp(V)[1] rtol = 1e-6 atol = 1e-9
        end
        Ge, γe = stationarity_measure(V; stationarity_norm=:euclidean)
        @test all(γe .>= 0) && sum(γe) ≈ 1
        @test Ge ≈ norm(V * γe)
        r > 1 && @test _kkt_gap(V' * V, γe) <= 1e-10 * opnorm(V)^2
    end
    a = randn(rng, 20)
    @test stationarity_measure(reshape(a, :, 1))[1] == norm(a, Inf)
    @test stationarity_measure([a -a])[1] <= 1e-12
    @test stationarity_measure([a -a 2a])[1] <= 1e-8
    @test stationarity_measure([a -a]; stationarity_norm=:euclidean)[1] <= 1e-12
    @test_throws ErrorException stationarity_measure([a -a]; stationarity_norm=:l1)
end

@testset "qp_simplex" begin
    rng = MersenneTwister(12)
    for r in 2:8
        W = randn(rng, 10, r)
        M = Symmetric(W' * W)
        γ = BCDMO.qp_simplex(M)
        @test all(γ .>= 0) && sum(γ) ≈ 1
        @test _kkt_gap(M, γ) <= (r <= 6 ? 1e-10 : 1e-6) * opnorm(Matrix(M))
    end
end

@testset "solve_subproblem" begin
    rng = MersenneTwister(13)
    nj, σ = 15, 3.0
    W = randn(rng, nj, nj); B = W * W' / nj
    V = randn(rng, nj, 2)
    for Bs in (nothing, B, [B, 2B])
        sol = solve_subproblem(V, Bs, σ)
        @test all(sol.γ .>= 0) && sum(sol.γ) ≈ 1
        @test sol.φmax <= 1e-8                     # condition (6)
        @test sol.residual <= 1e-10                # condition (7)
        @test maximum(V' * sol.s) < 0              # descent for every objective
    end
    g = randn(rng, nj)
    @test solve_subproblem(reshape(g, :, 1), nothing, σ).s ≈ -g ./ (2σ)
    @test solve_subproblem(V, zeros(nj, nj), σ).s ≈ solve_subproblem(V, nothing, σ).s
    for σb in (3.0, 1e4, 1e8)                       # exact dual method = Cholesky, also for large σ
        @test solve_subproblem(V, [B, B], σb).s ≈ solve_subproblem(V, B, σb).s rtol = 1e-10
    end
    # one matrix per objective, r = 3 and r = 5 (Newton method on the dual), against Clarabel;
    # an indefinite B_i (Cauchy loss) with σ allowed by Step 5
    for r in (3, 5)
        Vr = randn(rng, nj, r)
        Bv = [(W = randn(rng, nj, nj); W * W' / nj) for _ in 1:r]
        Bv[1] -= 0.5I
        sol = solve_subproblem(Vr, Bv, σ)
        @test all(sol.γ .>= 0) && sum(sol.γ) ≈ 1
        @test sol.residual <= 1e-10 && sol.φmax <= 0
        @test sol.s ≈ BCDMO._qcqp_clarabel(Vr, Bv, σ)[1] rtol = 1e-4
    end
    # linear model: s minimizes max_i φ_i (no perturbation improves it)
    sol = solve_subproblem(V, nothing, σ)
    φmax(z) = maximum(V' * z) + σ * dot(z, z)
    @test sol.φmax ≈ φmax(sol.s)
    @test all(φmax(sol.s .+ 1e-3 .* randn(rng, nj)) >= sol.φmax - 1e-12 for _ in 1:50)
end

@testset "acceptance test (Steps 5 and 6)" begin
    s = [3.0, 4.0]; σ = 2.0
    o(a) = BCDOptions(acceptance=a, α=0.1, ε=0.2)
    @test BCDMO._required_decrease(o(:epsilon), σ, s) ≈ 0.1 * 0.04 / 32
    @test BCDMO._required_decrease(o(:mixed), σ, s) ≈ min(0.1 * 0.04 / 32, 0.1 * 25)
    @test BCDMO._required_decrease(o(:sigma), σ, s) ≈ 0.1 * 2 * 25
    @test_throws ErrorException BCDMO._required_decrease(o(:other), σ, s)

    A = sparse([1.0 0; 0 1])
    Ppow = LpRegression([A], [[1.0, 1.0]], [1.5])
    Pcau = LpRegression([A], [[1.0, 1.0]], [1.5]; loss=:cauchy)
    @test BCDMO._eigenvalue_ok(Ppow, nothing, 0.5, 1.0)
    @test !BCDMO._eigenvalue_ok(Ppow, nothing, 0.4, 1.0)
    @test BCDMO._eigenvalue_ok(Ppow, [-3.0 * I(2)], 0.5, 1.0)      # PSD problem: test is 2σ ≥ θ
    @test !BCDMO._eigenvalue_ok(Pcau, [-3.0 * I(2)], 1.0, 1.0)     # λ_min(B + 2σI) = −1 < θ
    @test BCDMO._eigenvalue_ok(Pcau, [-3.0 * I(2)], 2.5, 1.0)      # λ_min = 2 ≥ θ
    @test !BCDMO._eigenvalue_ok(Pcau, -3.0 * Matrix(I(2)), 1.0, 1.0)
end

@testset "LpRegression: residual cache" begin
    for loss in (:power, :cauchy)
        rng = MersenneTwister(14)
        A = synthetic_matrix(80, 40; density=0.15, seed=3)
        P = lp_regression_split_rows(A, [1.5, 1.8]; seed=4, loss=loss)
        blocks = consecutive_blocks(40, 8)
        x = randn(rng, 40)
        Fx = objectives(P, x)
        @test Fx ≈ _F(P, x)
        ok_F = ok_d = ok_J = true
        for _ in 1:200
            idx = blocks[rand(rng, 1:5)]
            s = 0.1 .* randn(rng, length(idx))
            xt = copy(x); xt[idx] .+= s
            Ft = objectives_step(P, x, xt, idx, s)
            ok_F &= isapprox(Ft, _F(P, xt); rtol=1e-12)
            ok_d &= isapprox(BCDMO.objectives_delta(P, Ft, Fx), _F(P, xt) .- _F(P, x); rtol=1e-8, atol=1e-10)
            if rand(rng) < 0.5                     # accepted: the state moves to xt
                x = xt; Fx = Ft
            end
            ok_J &= isapprox(block_jacobian(P, x, idx), _J(P, x)[idx, :]; rtol=1e-12)
        end
        @test ok_F && ok_d && ok_J
        @test objectives(P, x) ≈ _F(P, x) rtol = 1e-12
        @test objectives(P, randn(rng, 40)) isa Vector{Float64}   # unrelated point: full recomputation

        # matrix passes: full recomputation = 1; block = Σ nnz(A_i[:, idx]) / Σ nnz(A_i)
        BCDMO.MATRIX_PASSES[] = 0.0
        y = randn(rng, 40)
        objectives(P, y)
        @test BCDMO.MATRIX_PASSES[] == 1.0
        block_jacobian(P, y, blocks[2])
        @test BCDMO.MATRIX_PASSES[] ≈ 1 + sum(nnz(Ai[:, blocks[2]]) for Ai in P.A) / sum(nnz, P.A)
    end
end

@testset "LpRegression: curvature matrices" begin
    A = synthetic_matrix(60, 30; density=0.2, seed=5)
    rng = MersenneTwister(15)
    b = [randn(rng, 60), randn(rng, 60)]
    x = randn(rng, 30); idx = collect(1:10)
    Pobj = LpRegression([A, A], b, [1.5, 1.7]; use_hessian=true, hessian_max_size=20)
    Pcom = LpRegression([A, A], b, [1.5, 1.7]; use_hessian=true, common_hessian=true, hessian_max_size=20)
    Bobj = curvature_matrices(Pobj, x, idx)
    @test length(Bobj) == 2 && all(Bi ≈ Bi' for Bi in Bobj)
    @test all(eigmin(Symmetric(Bi)) >= -1e-12 for Bi in Bobj)            # :power gives PSD matrices
    @test curvature_matrices(Pcom, x, idx) ≈ (Bobj[1] + Bobj[2]) / 2
    @test curvature_matrices(Pobj, x, collect(1:30)) === nothing          # block larger than hessian_max_size
    @test curvature_bound(Pobj) > 0 && curvature_psd(Pobj)
end

@testset "derivatives of the other problems" begin
    rng = MersenneTwister(16)
    blocks = consecutive_blocks(12, 4)
    for P in (JOS1(12), linear_power_blocks(blocks, 3; p=1.5, overlap=0.1),
              Scalarized(JOS1(12), [0.3, 0.7]))
        x = randn(rng, 12)
        J = _fd_jacobian(P, x)
        @test block_jacobian(P, x, collect(1:12)) ≈ J rtol = 1e-6
        @test block_jacobian(P, x, blocks[2]) ≈ J[blocks[2], :] rtol = 1e-6
    end
end

@testset "Algorithm 1: invariants" begin
    A = synthetic_matrix(120, 60; density=0.1, seed=6)
    blocks = consecutive_blocks(60, 10)
    x0 = randn(MersenneTwister(17), 60)
    mk() = lp_regression_same_matrix(A, [1.5, 1.7]; seed=7)
    opts = BCDOptions(ε=1e-2, store_history=true)
    x, F, st = bcdmo(mk(), x0, blocks; opts=opts)
    Pf = mk()                                     # fresh problem: values without the cache
    @test st.status == :converged
    @test st.Gfinal <= opts.ε
    @test stationarity_measure(block_jacobian(Pf, x, collect(1:60)))[1] <= opts.ε
    @test F ≈ objectives(Pf, x) rtol = 1e-10
    @test length(st.history) == st.iter + 1
    @test all(all(st.history[k+1] .< st.history[k]) for k in 1:st.iter)   # every objective decreases
    @test st.fevals == st.iter + st.doublings - st.doublings_step5 + 1
    # reuse_gradients only saves the gradient of Step 7
    x2, _, st2 = bcdmo(mk(), x0, blocks; opts=BCDOptions(ε=1e-2, reuse_gradients=false))
    @test x2 == x
    @test st2.grad_evals ≈ st.grad_evals + st.full_measure_evals
    # difference_test does not change the iterates on this problem
    x3, _, _ = bcdmo(mk(), x0, blocks; opts=BCDOptions(ε=1e-2, difference_test=true))
    @test x3 ≈ x
    # block 0 only: every step is a step in block 0
    _, _, st4 = bcdmo(mk(), x0, blocks; opts=BCDOptions(ε=1e-2, use_blocks=false))
    @test st4.block0_steps == st4.iter && st4.block_measure_evals == 0
    @test st4.grad_evals ≈ st4.full_measure_evals
    # stopping by iterations and evaluations
    @test bcdmo(mk(), x0, blocks; opts=BCDOptions(ε=1e-8, maxiter=5))[3].status == :maxiter
    stf = bcdmo(mk(), x0, blocks; opts=BCDOptions(ε=1e-8, max_fevals=20))[3]
    @test stf.status == :max_fevals && stf.fevals >= 20   # checked only after a rejection
    # argument checks
    @test_throws AssertionError bcdmo(mk(), x0, [collect(1:30), collect(30:60)])
    @test_throws AssertionError bcdmo(mk(), x0, blocks; opts=BCDOptions(σ0=0.5))
    @test_throws AssertionError bcdmo(mk(), x0, blocks; opts=BCDOptions(sigma_decrease=3.0))
end

@testset "steepest descent" begin
    A = synthetic_matrix(120, 60; density=0.1, seed=6)
    x0 = randn(MersenneTwister(17), 60)
    mk() = lp_regression_same_matrix(A, [1.5, 1.7]; seed=7)
    F0 = objectives(mk(), x0)
    for kw in ((;), (; bb_step=true, memory=10))
        x, F, st = steepest_descent(mk(), x0; ε=1e-2, kw...)
        @test st.status == :converged && st.Gfinal <= 1e-2
        @test F ≈ objectives(mk(), x) rtol = 1e-10
        @test all(F .< F0)
        @test st.fevals == st.iter + st.doublings + 1
        @test st.grad_evals == st.full_measure_evals == st.iter + 1
    end
end

@testset "Pareto filter and metrics" begin
    F = [1.0 2.0 3.0 2.5 1.0;
         3.0 2.0 1.0 2.5 3.0]
    @test nondominated(F) == [1, 2, 3, 5]          # column 4 is dominated by column 2; 1 and 5 tie
    @test hypervolume([1.0 2.0; 3.0 2.0], [4.0, 4.0]) ≈ 5.0
    @test hypervolume([1.0 2.0; 3.0 2.0; 1.0 1.0], [4.0, 4.0, 2.0]) ≈ 5.0
    @test hypervolume(reshape([5.0, 1.0], 2, 1), [4.0, 4.0]) == 0.0
    τ, ρ = performance_profile([1.0 2.0; 3.0 1.5; 2.0 Inf])
    @test τ == [1.0, 2.0] && ρ ≈ [2/3 1/3; 1 2/3]
    @test block_lipschitz_ratio(sparse(Matrix(1.0I, 4, 4)), consecutive_blocks(4, 2)) ≈ 1.0 rtol = 1e-8
end
