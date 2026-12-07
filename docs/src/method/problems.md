# Problemas-teste

## Interface

Um problema é um subtipo de [`AbstractMOProblem`](@ref) com [`nobjectives`](@ref), [`nvariables`](@ref),
[`objectives`](@ref) e [`block_jacobian`](@ref)`(P, x, idx)` (a matriz ``|idx|\times r`` dos gradientes parciais).
Opcionais: [`objectives_step`](@ref) (``F`` num ponto que difere de ``x`` só no bloco `idx`, barato quando o
problema guarda estado), [`curvature_matrices`](@ref) (as matrizes ``B_{i,(j)}``; `nothing` dá o modelo linear),
[`curvature_bound`](@ref) e [`curvature_psd`](@ref).

## Família 1: regressão em ℓp ([`LpRegression`](@ref))

```math
f_i(x) = \sum_{l} \varrho\big((A_ix-b_i)_l\big),
```

com a perda

```math
\varrho(t) = \frac{|t|^{p_i}}{p_i} \qquad (\texttt{loss = :power}, \text{ convexa})
```

ou a perda do tipo Cauchy (com ``p_i = 2``, a perda de Cauchy usual)

```math
\varrho(t) = \log\big(1+|t|^{p_i}\big) \qquad (\texttt{loss = :cauchy}, \text{ não convexa}),
```

e ``1 < p_i \le 2``; o gradiente é ``(p_i-1)``-Hölder. Com a perda do tipo Cauchy, ``\varrho''(t) < 0`` para
``|t|^p > p-1``, de modo que as ``f_i`` não são convexas, e as cotas de Hölder são as mesmas.

- **Construção (a)** ([`lp_regression_same_matrix`](@ref)): ``A_i = A`` para todo ``i``, com ``b_i\sim N(0,I)``
  independentes (semente 2 nos experimentos).
- **Construção (b)** ([`lp_regression_split_rows`](@ref)): as linhas de ``A`` são repartidas aleatoriamente em
  ``r`` grupos de tamanhos quase iguais, ``A_1,\dots,A_r``, com ``b_i\sim N(0,I)`` (semente 2).
- **Modelo de segunda ordem** (`use_hessian = true`): ``B_{i,(j)} = A_{i,(j)}^T \tilde D_i A_{i,(j)}``, com a
  derivada segunda da perda truncada em ``D = 1`` (limitada a ``[-D, D]`` na perda do tipo Cauchy, em que pode ser
  negativa); `common_hessian = true` usa a média ``(1/r)\sum_i B_{i,(j)}`` em todos os objetivos (subproblema com
  uma só fatoração de Cholesky); blocos com mais de `hessian_max_size` coordenadas usam o modelo linear. Nos
  experimentos, `hessian_max_size = 2000` (modelo `:hess`), de modo que o bloco 0 também tem Hessiana densa
  quando ``n\le 2000`` (ch7-8-b2, Franz7, sintética com ``n = 2000``); a variante só bloco 0 de segunda ordem usa
  5000 (modelo `:hess_total`).
- **Cache dos resíduos.** O problema guarda ``A_ix-b_i``, os pesos e os valores no iterado atual. Um passo no bloco
  ``j`` muda só as linhas em que ``A_i(:,J_j)`` tem elementos não nulos, de modo que um gradiente parcial ou uma
  avaliação no ponto tentativo custa ``\mathrm{nnz}(A_i(:,J_j))``. O cache é recalculado do zero a cada 1000
  passos aceitos.

**Dados.** [`synthetic_matrix`](@ref)`(m, n; density, seed)` (gaussiana esparsa, sem coluna nula);
[`scale_blocks`](@ref) multiplica as colunas do bloco ``j`` por ``10^{c(j-1)/(q-1)}``, de modo que as escalas dos
blocos vão de 1 a ``10^c``; [`read_matrix`](@ref) lê um arquivo Matrix Market. Instâncias sintéticas dos
experimentos:

| ``n`` | ``m`` | densidade | tamanho do bloco | ``q`` |
| :--- | :--- | :--- | :--- | :--- |
| 50 | 200 | 0,1 | 5 | 10 |
| 1000 | 3000 | 0,005 | 50 | 20 |
| 2000 | 6000 | 0,002 | 100 | 20 |
| 5000 | 15000 | 0,001 | 100 | 50 |

A Família 1 com ``r = 3`` (Tab. 1) usa a construção (b) de uma matriz ``300\times50`` de densidade 0,1, blocos de
5 e ``p = (1{,}5; 1{,}7; 1{,}9)``.

## Matrizes reais

Nove matrizes da coleção SuiteSparse [Davis2011University](@cite), as mesmas usadas no caso escalar
[Amaral2026Flexible](@cite). Os nomes são os identificadores da coleção, que os herdou da coleção de matrizes
inteiras de Jean-Guillaume Dumas (prefixo `JGD_` dos grupos); a coleção não explica as siglas. Todas são do tipo
"problema combinatório", com entradas inteiras. Usamos ``q = 10`` blocos consecutivos de tamanho
``\lceil n/10\rceil``.

| Matriz | Grupo | Origem | Linhas | Colunas (``n``) | Não nulos |
| :--- | :--- | :--- | ---: | ---: | ---: |
| ch6-6-b3 | JGD\_Homology | complexos simpliciais (homologia), V. Welker | 5 400 | 2 400 | 21 600 |
| ch7-8-b2 | JGD\_Homology | idem | 11 760 | 1 176 | 35 280 |
| mk10-b3 | JGD\_Homology | idem | 4 725 | 3 150 | 18 900 |
| Franz5 | JGD\_Franz | cohomologia de anéis, M. Franz | 7 382 | 2 882 | 44 056 |
| Franz6 | JGD\_Franz | idem | 7 576 | 3 016 | 45 456 |
| Franz7 | JGD\_Franz | idem | 10 164 | 1 740 | 40 424 |
| Franz8 | JGD\_Franz | idem | 16 728 | 7 176 | 100 368 |
| Franz9 | JGD\_Franz | idem | 19 588 | 4 164 | 97 508 |
| Franz10 | JGD\_Franz | idem | 19 588 | 4 164 | 97 508 |

Fonte: páginas das matrizes em [sparse.tamu.edu](https://sparse.tamu.edu/) (grupos
[JGD\_Homology](https://sparse.tamu.edu/JGD_Homology) e [JGD\_Franz](https://sparse.tamu.edu/JGD_Franz)).

## Família 2 ([`LinearPower`](@ref))

```math
f_i(x) = \langle a_i, x\rangle + \tfrac1p\sum_{l=1}^n |x_l|^p ,
```

[`linear_power_blocks`](@ref)`(blocks, r; p, overlap = ω, seed)`: os blocos são atribuídos alternadamente aos
objetivos; nos seus blocos, ``a_i`` é normal padrão, e nos demais é normal padrão vezes ``\omega``. Com
``\omega = 0``, ``G_j(0) = 0`` para todo bloco próprio e ``G(0) > 0``. Nos experimentos: ``r = 2``, ``p = 1{,}5``,
``n = 100``, blocos de 5.

## Outros

- [`JOS1`](@ref): ``f_1 = \|x\|^2/n``, ``f_2 = \|x - 2\cdot\mathbf 1\|^2/n`` (testes).
- [`Scalarized`](@ref): soma ponderada ``\sum_i w_if_i`` como problema com ``r = 1`` (o método escalar por blocos);
  usada nas frentes da soma ponderada.
- FF1 [Fonseca1995Overview](@cite) com ``a = \mathbf 1/\sqrt n``: ``f_{1,2}(x) = 1-\exp(-\|x\mp a\|^2)``; definido
  em `experiments/instances.jl` (usado na Fig. S3 e na frente F6 da Tab. S2).
