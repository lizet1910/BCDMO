# Compared methods

All the methods stop with ``G(x^k)\le\epsilon`` (same measure and same norm as Algorithm 1) and start from the
same points.

| Name in the pipeline | Method |
| :--- | :--- |
| `blocks` | Algorithm 1, rule `:per_block`, ``\rho=\sqrt2`` |
| `rule_i`, `rule_ii` | Algorithm 1 with rules (i) `:global` and (ii) `:decrease` |
| `block0` | block-0-only variant, ``\sigma^{k+1} = \max\{1,\sigma/\sqrt2\}`` |
| `block0_rho2`, `block0_reset` | block-0-only variant with ``\rho = 2`` and with ``\sigma`` reset to 1 (S2.1) |
| `blocks_rho2` | Algorithm 1 with ``\rho = 2`` (S1.2) |
| `blocks_mixed`, `blocks_sigma` | Algorithm 1 with the acceptance tests `:mixed` and `:sigma` (S1.3) |
| `fs` | steepest descent method of Fliege and Svaiter [Fliege2000Steepest](@cite) (FS) |
| `fsbb` | FS with a Barzilai–Borwein initial step and a nonmonotone line search (FS-BB) |

All the parameters of each method are in the header of `experiments/methods.jl`.

## FS and FS-BB ([`steepest_descent`](@ref))

At ``x^k``, with ``V_k = [\nabla f_1(x^k)\cdots\nabla f_r(x^k)]``, ``\gamma`` minimizes
``\tfrac12\gamma^TV_k^TV_k\gamma`` over the simplex and ``d = -V_k\gamma`` (the steepest descent direction of
[Fliege2000Steepest](@cite), up to a positive factor). The step ``t`` is the first of ``t_0, t_0/2, t_0/4, \dots``
(``t\ge10^{-20}``; otherwise, status `:min_step`) with

```math
F(x^k + t d) \le F_{\rm ref} + c\, t\, V_k^T d ,\qquad c = 10^{-4},
```

componentwise.

- **FS:** ``t_0 = 1`` and ``F_{\rm ref} = F(x^k)`` (Armijo, monotone).
- **FS-BB:** ``t_0 = \langle s,s\rangle/\langle s,y\rangle`` truncated to ``[10^{-10}, 10^{10}]``, with
  ``s = x^k - x^{k-1}`` and ``y = (V_k - V_{k-1})\gamma``, with the ``\gamma`` of ``x^k``,
  [Barzilai1988TwoPoint](@cite); ``t_0 = 1`` if ``\langle s,y\rangle\le 0`` and at ``k = 0``. ``F_{\rm ref}`` is
  the componentwise maximum of the last ``\min(k, M)+1`` values of ``F``, the max-type nonmonotone test of
  [Mita2019Nonmonotone](@cite) (Alg. 3); ``M = 0`` is the monotone test.

!!! note "Memory convention"
    `memory = M` keeps ``\min(k,M)+1`` values, as in [Mita2019Nonmonotone](@cite). The `:original` protocol
    uses `memory = 9` (the last 10 values), and the `:current` protocol, `memory = 10`. The combination of the
    nonmonotone test with the BB initial step is the multiobjective analogue of the spectral gradient method used
    in [Amaral2026Flexible](@cite). The variant of [Chen2023BarzilaiBorwein](@cite), which uses BB steps to balance
    the scales of the objectives, was not included, since here the scales differ across blocks.

Each iteration of FS and of FS-BB costs one full gradient; the evaluations of ``F`` in the line search are counted
in `fevals` and, for Family 1, in the matrix passes.
