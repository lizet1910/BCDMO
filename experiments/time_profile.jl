# Composition of the time (S1.4): the loops of Algorithm 1 (per-block rule with ρ = √2, test of Step 6,
# linear model), of the variant with block 0 only and of FS-BB, rewritten with stopwatches around the same
# functions of the library.
# Components:
#   grad    block_jacobian (partial or full gradients);
#   G       stationarity_measure (G_j or G_0);
#   sub     curvature matrices, test of Step 5 and subproblem (FS-BB: γ, BB step and reference value);
#   F       evaluation of F at the trial point;
#   copy    construction of the trial point;
#   sync    update of the stored residuals after an accepted step;
#   rest    loop, choice of the block, tests.
# Instances: ch7-8-b2, Franz5, Franz9 (construction (a), 3 points) and the synthetic matrix n = 2000, c = 1
# (1 point); ε = 1e-2, maxiter = 3e5. Before the first point of each instance, checks that the loop with
# stopwatches makes the same iterations as bcdmo. FS-BB keeps the protocol's memory (methods.jl).
#
#   julia --project=experiments experiments/time_profile.jl [protocol]
#
# Output: experiments/results/time_profile/time_profile_<protocol>.csv (one line per run).

include(joinpath(@__DIR__, "common.jl"))
include(joinpath(@__DIR__, "instances.jl"))
include(joinpath(@__DIR__, "methods.jl"))

const COMPONENTS = (:grad, :G, :sub, :F, :copy, :sync)

macro timed_in(t, k, ex)
    quote
        local a = time_ns()
        local v = $(esc(ex))
        $(esc(t))[$(esc(k))] += (time_ns() - a) / 1e9
        v
    end
end

"Loop of Algorithm 1 with stopwatches (per-block rule with ρ = √2, test of Step 6)."
function bcdmo_timed(P, x0, blocks; ε=1e-2, α=1e-4, θ=1.0, maxiter=300_000, use_blocks=true)
    t = Dict(k => 0.0 for k in COMPONENTS)
    n = nvariables(P); q = length(blocks); all_coords = collect(1:n)
    σb = fill(1.0, q + 1); active = trues(q); last_block = 0; iter = 0; ge = 0.0
    rng = MersenneTwister(1)
    x = Vector{Float64}(x0); Fx = objectives(P, x)
    t0 = time_ns(); converged = false
    while iter < maxiter && !converged
        fill!(active, use_blocks); nat = use_blocks ? q : 0
        accepted = false
        while !accepted
            @timed_in t :sync BCDMO._synchronize!(P, x)
            if nat == 0
                V = @timed_in t :grad block_jacobian(P, x, all_coords); ge += 1
                G0 = @timed_in t :G stationarity_measure(V)[1]
                G0 <= ε && (converged = true; break)
                j = 0; idx = all_coords
            else
                j = BCDMO._choose_block(active, last_block, q, :cyclic, rng); idx = blocks[j]
                V = @timed_in t :grad block_jacobian(P, x, idx); ge += length(idx) / n
                Gj = @timed_in t :G stationarity_measure(V)[1]
                Gj <= ε && (active[j] = false; nat -= 1; continue)
            end
            σ = σb[j+1]
            while true
                a = time_ns()
                Bs = curvature_matrices(P, x, idx)
                while !BCDMO._eigenvalue_ok(P, Bs, σ, θ)
                    σ *= 2
                end
                sol = solve_subproblem(V, Bs, σ)
                t[:sub] += (time_ns() - a) / 1e9
                xt = @timed_in t :copy (y = copy(x); y[idx] .+= sol.s; y)
                Ft = @timed_in t :F objectives_step(P, x, xt, idx, sol.s)
                if all(Ft .<= Fx .- α * ε^2 / (16σ))
                    x = xt; Fx = Ft; σb[j+1] = max(1.0, σ / sqrt(2)); iter += 1
                    j > 0 && (last_block = j)
                    accepted = true; break
                end
                σ *= 2
            end
        end
    end
    return (iter=iter, ge=ge, total=(time_ns() - t0) / 1e9, t=t, converged=converged)
end

"Loop of FS-BB with stopwatches, as in steepest_descent (reference over the last memory + 1 values)."
function fsbb_timed(P, x0; ε=1e-2, c=1e-4, memory, maxiter=300_000)
    t = Dict(k => 0.0 for k in COMPONENTS)
    n = nvariables(P); all_coords = collect(1:n)
    x = Vector{Float64}(x0); Fx = objectives(P, x); hist = [copy(Fx)]
    xprev = Float64[]; Vprev = zeros(0, 0); iter = 0
    t0 = time_ns(); converged = false
    while iter < maxiter
        V = @timed_in t :grad block_jacobian(P, x, all_coords)
        G0 = @timed_in t :G stationarity_measure(V)[1]
        G0 <= ε && (converged = true; break)
        a = time_ns()
        γ = BCDMO.qp_simplex(Symmetric(Matrix(V' * V)))
        d = -(V * γ); slopes = V' * d; τ = 1.0
        if !isempty(xprev)
            s = x .- xprev; y = (V .- Vprev) * γ; sy = dot(s, y)
            τ = sy > 0 ? clamp(dot(s, s) / sy, 1e-10, 1e10) : 1.0
        end
        Fref = reduce((u, v) -> max.(u, v), hist)
        t[:sub] += (time_ns() - a) / 1e9
        while true
            xt = @timed_in t :copy (x .+ τ .* d)
            Ft = @timed_in t :F objectives(P, xt)
            if all(Ft .<= Fref .+ c * τ .* slopes)
                xprev = x; Vprev = V; x = xt; Fx = Ft; break
            end
            τ /= 2
        end
        push!(hist, copy(Fx)); length(hist) > memory + 1 && popfirst!(hist)
        iter += 1
    end
    return (iter=iter, ge=float(iter + 1), total=(time_ns() - t0) / 1e9, t=t, converged=converged)
end

function main(args)
    protocol = isempty(args) ? :current : Symbol(args[1])
    memory = PROTOCOLS[protocol].fsbb_memory
    cases = Any[((kind=:real, name=name, construction=:a), 3) for name in ("ch7-8-b2", "Franz5", "Franz9")]
    push!(cases, ((kind=:synthetic, n=2000, c=1.0, construction=:a), 1))
    header = ["instance", "method", "k", "iter", "grad_evals", "elapsed", string.(COMPONENTS)..., "rest", "provenance"]
    BLAS.set_num_threads(1)     # times in one thread, as in runner.jl
    rows = Any[]; prov = provenance()
    file = joinpath(RESULTS, "time_profile", "time_profile_$(protocol).csv")
    warm_up()
    for (spec, N) in cases, k in 1:N
        P, blocks, x0 = instance(spec, k)
        if k == 1
            _, _, e = bcdmo(P, x0, blocks; opts=BCDOptions(ε=1e-2, maxiter=300_000))
            r = bcdmo_timed(P, x0, blocks)
            e.iter == r.iter || error("$(label(spec)): bcdmo $(e.iter) iterations, timed loop $(r.iter)")
        end
        for (method, f) in (("blocks", () -> bcdmo_timed(P, x0, blocks)),
                            ("block0", () -> bcdmo_timed(P, x0, blocks; use_blocks=false)),
                            ("fsbb", () -> fsbb_timed(P, x0; memory=memory)))
            r = f()
            rest = r.total - sum(values(r.t))
            push!(rows, Any[label(spec), method, k, r.iter, r.ge, r.total, (r.t[c] for c in COMPONENTS)..., rest, prov])
            @printf("%-50s %-7s %d  iter %7d  time %8.3f s\n", label(spec), method, k, r.iter, r.total)
            write_csv(file, header, rows)
        end
    end
end

main(ARGS)
