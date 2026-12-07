# Medidas e subproblema

## Medida de estacionariedade

[`stationarity_measure`](@ref)`(V)` recebe ``V = [\nabla_{(j)}f_1(x)\ \cdots\ \nabla_{(j)}f_r(x)]`` e devolve
``(G_j(x), \gamma)``:

| ``r`` | método |
| :--- | :--- |
| 1 | ``\|\nabla_{(j)} f_1(x)\|_\infty`` |
| 2 | busca da razão áurea em ``t\in[0,1]``, ``\gamma = (t, 1-t)`` (a função é convexa), 80 iterações, mais os extremos |
| 3 | duas buscas da razão áurea encaixadas no triângulo, 60 iterações em cada busca |
| ``\ge 4`` | programa linear resolvido pelo HiGHS |

Para ``r = 2, 3`` o valor é o de um ``\gamma`` viável, portanto uma **cota superior** de ``G_j(x)``: quando o teste
do Passo 7 vale, ``x^k`` é de fato ``\epsilon``-Pareto-estacionário. Com `stationarity_norm = :euclidean`, ``G_j``
é a norma euclidiana do elemento de norma mínima do fecho convexo, calculado por [`BCDMO.qp_simplex`](@ref).

## Subproblema do bloco

Com ``g_i = \nabla_{(j)} f_i(x^k)`` e ``B_i = B_{i,(j)}(x^k)``, os modelos são

```math
\varphi_i(z) = \langle g_i, z\rangle + \tfrac12\langle B_i z, z\rangle + \sigma\|z\|^2 ,
\qquad \min_{z}\ \max_{1\le i\le r} \varphi_i(z).
```

Um par ``(s,\gamma)``, com ``\gamma\in\Delta^{r-1}``, é **aceitável** se ``\varphi_i(s)\le 0`` para todo ``i`` (condição (6)) e
``\|\sum_i\gamma_i\nabla\varphi_i(s)\|\le\theta\|s\|`` (condição (7)). O manuscrito só exige um par aceitável;
[`solve_subproblem`](@ref) calcula o minimizador exato, para o qual o resíduo de (7) é zero a menos de arredondamento (o maior resíduo fica em
`max_residual`; abaixo de ``10^{-12}`` em todos os experimentos):

| modelos | cálculo |
| :--- | :--- |
| lineares, ``B_i = 0`` | ``\gamma`` minimiza ``\tfrac12\gamma^T V^TV\gamma`` no simplex, ``s = -V\gamma/(2\sigma)`` |
| matriz comum ``B_i = B`` | Cholesky de ``B + 2\sigma I``, ``W = (B+2\sigma I)^{-1}V``, ``\gamma`` minimiza ``\tfrac12\gamma^T V^T W\gamma``, ``s = -W\gamma`` |
| uma matriz por objetivo, ``r \le 6`` | método dual exato: ``s(\gamma) = -(\sum_i\gamma_i H_i)^{-1}\sum_i\gamma_i g_i``, com ``H_i = B_i + 2\sigma I``; o dual côncavo é maximizado no simplex (bisseção para ``r = 2``; para ``3\le r\le 6``, método de Newton no simplex em que cada passo resolve um problema quadrático no simplex por enumeração das faces, com busca de Armijo) |
| uma matriz por objetivo, ``r \ge 7`` | problema com restrições quadráticas resolvido pelo Clarabel |

`qp_simplex` (mínimo de ``\tfrac12\gamma^TM\gamma`` no simplex) usa a fórmula fechada para ``r = 2``, a enumeração
exata das faces para ``3\le r\le 6`` e o Clarabel para ``r\ge 7``.

!!! note "Por que o método dual exato"
    Com uma matriz por objetivo, a tolerância absoluta de um solver cônico devolvia passos com
    ``\max_i\varphi_i(s) > 0`` quando ``\sigma`` era grande, o que causava rejeições, duplicações de ``\sigma`` e
    blocos descartados. O método dual não tem essa tolerância. Nos experimentos, o modelo de segunda ordem usa
    uma matriz comum a todos os objetivos, resolvida por Cholesky, de modo que essa mudança não afeta nenhum
    experimento.

## Passo 5

``\lambda_{\min}(B_i + 2\sigma I)\ge\theta`` é testado por uma fatoração de Cholesky de ``B_i + (2\sigma-\theta)I``;
sem matrizes, ou quando o problema declara as matrizes semidefinidas positivas ([`curvature_psd`](@ref); verdadeiro
na perda potência, falso na do tipo Cauchy), basta ``2\sigma\ge\theta``.
