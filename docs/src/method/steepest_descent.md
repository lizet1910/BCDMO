# Métodos comparados

Todos os métodos param com ``G(x^k)\le\epsilon`` (mesma medida e mesma norma do Algoritmo 1) e partem dos mesmos
pontos.

| Nome no pipeline | Método |
| :--- | :--- |
| `blocks` | Algoritmo 1, regra `:per_block`, ``\rho=\sqrt2`` |
| `rule_i`, `rule_ii` | Algoritmo 1 com as regras (i) `:global` e (ii) `:decrease` |
| `block0` | variante só bloco 0, ``\sigma^{k+1} = \max\{1,\sigma/\sqrt2\}`` |
| `block0_rho2`, `block0_reset` | variante só bloco 0 com ``\rho = 2`` e com ``\sigma`` reiniciado em 1 (S2.1) |
| `blocks_rho2` | Algoritmo 1 com ``\rho = 2`` (S1.2) |
| `blocks_mixed`, `blocks_sigma` | Algoritmo 1 com os testes de aceitação `:mixed` e `:sigma` (S1.3) |
| `fs` | máxima descida de Fliege e Svaiter [Fliege2000Steepest](@cite) (FS) |
| `fsbb` | FS com passo inicial de Barzilai–Borwein e busca não monótona (FS-BB) |

Todos os parâmetros de cada método estão no cabeçalho de `experiments/methods.jl`.

## FS e FS-BB ([`steepest_descent`](@ref))

Em ``x^k``, com ``V_k = [\nabla f_1(x^k)\cdots\nabla f_r(x^k)]``, ``\gamma`` minimiza ``\tfrac12\gamma^TV_k^TV_k\gamma``
no simplex e ``d = -V_k\gamma`` (a direção de máxima descida de [Fliege2000Steepest](@cite), a menos de um fator
positivo). O passo ``t`` é o primeiro de ``t_0, t_0/2, t_0/4, \dots`` (``t\ge10^{-20}``; senão, status `:min_step`)
com

```math
F(x^k + t d) \le F_{\rm ref} + c\, t\, V_k^T d ,\qquad c = 10^{-4},
```

componente a componente.

- **FS:** ``t_0 = 1`` e ``F_{\rm ref} = F(x^k)`` (Armijo, monótona).
- **FS-BB:** ``t_0 = \langle s,s\rangle/\langle s,y\rangle`` truncado em ``[10^{-10}, 10^{10}]``, com
  ``s = x^k - x^{k-1}`` e ``y = (V_k - V_{k-1})\gamma``, com o ``\gamma`` de ``x^k``, [Barzilai1988TwoPoint](@cite); ``t_0 = 1`` se
  ``\langle s,y\rangle\le 0`` e em ``k = 0``. ``F_{\rm ref}`` é o máximo componente a componente dos últimos
  ``\min(k, M)+1`` valores de ``F``, o teste não monótono do tipo máximo de [Mita2019Nonmonotone](@cite)
  (Alg. 3); ``M = 0`` é o teste monótono.

!!! note "Convenção da memória"
    `memory = M` guarda ``\min(k,M)+1`` valores, como em [Mita2019Nonmonotone](@cite). O protocolo `:original`
    usa `memory = 9` (os últimos 10 valores), e o protocolo `:current`, `memory = 10`. A combinação do teste não monótono com o passo
    inicial BB é o análogo multiobjetivo do gradiente espectral usado em [Amaral2026Flexible](@cite). A variante
    de [Chen2023BarzilaiBorwein](@cite), que usa passos BB para equilibrar as escalas dos objetivos, não foi
    incluída, pois aqui as escalas diferem entre os blocos.

Cada iteração de FS e de FS-BB custa um gradiente completo; as avaliações de ``F`` da busca entram em `fevals` e,
na Família 1, nas passadas pela matriz.
