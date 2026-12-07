# Algoritmo 1

Consideramos o problema

```math
\min_{x\in\mathbb{R}^n}\ F(x) = (f_1(x),\dots,f_r(x)),
```

com as ``f_i`` continuamente diferenciáveis e não necessariamente convexas. Minimizar ``F`` significa procurar
pontos **Pareto-ótimos**: ``x^*`` é Pareto-ótimo se não existe ``x`` com ``f_i(x)\le f_i(x^*)`` para todo ``i`` e
``f_i(x)<f_i(x^*)`` para algum ``i``, isto é, nenhum objetivo pode diminuir sem que outro aumente. A condição
necessária de primeira ordem correspondente é a **estacionariedade de Pareto**: existe ``\gamma\in\Delta^{r-1}``
(o simplex unitário) com ``\sum_i\gamma_i\nabla f_i(x^*)=0``; equivalentemente, não existe direção que diminua
todos os objetivos ao mesmo tempo [Fliege2000Steepest](@cite).

As variáveis são repartidas em ``q`` blocos próprios ``J_1,\dots,J_q``; o bloco 0 é o espaço inteiro. Para um
bloco ``j``, ``U_j`` é a matriz formada pelas colunas da identidade com índices em ``J_j``,
``s_{(j)}\in\mathbb{R}^{n_j}`` é um passo no bloco e ``\nabla_{(j)} f_i(x) = U_j^T\nabla f_i(x)`` é a restrição do
gradiente às coordenadas do bloco.

**Gradiente Hölder-contínuo em cada bloco.** Para cada objetivo ``i`` e bloco ``j`` existem ``H_{i,j}>0`` e
``\beta_{i,j}\in(0,1]`` tais que

```math
\|\nabla_{(j)}f_i(x+U_js_{(j)})-\nabla_{(j)}f_i(x)\| \le H_{i,j}\,\|s_{(j)}\|^{\beta_{i,j}}
\quad\text{para todo } x \text{ e todo } s_{(j)} .
```

Ou seja, o gradiente parcial de ``f_i`` no bloco ``j`` varia de forma controlada quando só as variáveis desse bloco
mudam; com ``\beta_{i,j}=1``, é a condição de Lipschitz. Essa condição implica a desigualdade usada na análise do
manuscrito (Hipótese A1),
``f_i(x+U_js_{(j)}) \le f_i(x)+\langle\nabla_{(j)}f_i(x),s_{(j)}\rangle+L_{i,j}\|s_{(j)}\|^{1+\beta_{i,j}}``, com
``L_{i,j}=H_{i,j}/(1+\beta_{i,j})``. As constantes de cada bloco nunca precisam ser maiores que as do bloco 0 e podem
ser bem menores, o que permite passos maiores. Na regressão em ``\ell_p`` com ``p\in(1,2]``, vale com
``\beta_{i,j}=p-1``.

As matrizes ``B_{i,(j)}(x)`` do modelo são simétricas, com ``\|B_{i,(j)}(x)\|\le B`` para algum ``B\ge1``
(Hipótese A2); no modelo linear, ``B_{i,(j)}=0``. Uma duplicação no Passo 5 só ocorre se ``\sigma<(B+\theta)/2``.

A **medida de estacionariedade no bloco j** é

```math
G_j(x) = \min_{\gamma\in\Delta^{r-1}} \Big\| \sum_{i=1}^r \gamma_i \nabla_{(j)} f_i(x) \Big\|_\infty ,
\qquad G(x) = G_0(x),
```

e ``x`` é ``\epsilon``-Pareto-estacionário quando ``G(x)\le\epsilon``.

## Passos

Dados: ``x^0``, ``\alpha\in(0,1)``, ``\theta>0``, ``\epsilon\in(0,1)``, ``\sigma_0\ge 1``; um parâmetro
``\sigma_\ell = \sigma_0`` por bloco ``\ell = 0,\dots,q``.

1. ``C \leftarrow \{1,\dots,q\}``.
2. Se ``C = \emptyset``, vá ao Passo 7; senão, escolha ``j \in C`` (o manuscrito não fixa a escolha; o código usa a ordem
   cíclica, padrão, ou aleatória, `selection = :random`).
3. Se ``G_j(x^k) \le \epsilon``, retire ``j`` de ``C`` e volte ao Passo 2.
4. ``\sigma \leftarrow \sigma_j``.
5. Enquanto ``\lambda_{\min}(B_{i,(j)}(x^k) + 2\sigma I) < \theta`` para algum ``i``, dobre ``\sigma``. Calcule um
   par aceitável ``(s,\gamma)`` do subproblema do bloco ([Medidas e subproblema](subproblem.md)) e
   ``x^{\rm trial} = x^k + U_j s``.
6. Se ``f_i(x^{\rm trial}) \le f_i(x^k) - \alpha\epsilon^2/(16\sigma)`` para todo ``i``, aceite o passo e atualize
   os parâmetros (regra abaixo); senão, dobre ``\sigma`` e volte ao Passo 5.
7. Se ``G_0(x^k) \le \epsilon``, pare; senão, tome ``j = 0`` (passo conjunto em todas as variáveis) e vá ao
   Passo 4.

O único teste de parada é ``G(x^k)\le\epsilon`` no Passo 7, de modo que o ponto devolvido é
``\epsilon``-Pareto-estacionário. ``G_0`` só é calculada quando todos os blocos próprios passaram no teste do
Passo 3.

!!! note "Diferença em relação ao manuscrito: limite de duplicações no Passo 6"
    A implementação segue os passos acima, com uma diferença: o número de rejeições consecutivas do mesmo passo no
    Passo 6, isto é, de duplicações de ``\sigma`` na mesma tentativa, é limitado a 30 (opção `max_doublings`), o
    que corresponde a multiplicar ``\sigma`` por ``2^{30}\approx10^9``. Ao exceder o limite, um bloco próprio sai de
    ``C`` até o próximo passo aceito (contado em `numerical_discards`), e, no bloco 0, a execução para com status
    `:stagnation`. Em aritmética exata, o teste do Passo 6 é satisfeito depois de um número finito de duplicações
    (Teorema 4.1 do manuscrito); em ponto flutuante, quando o decréscimo exigido ``\alpha\epsilon^2/(16\sigma)``
    fica abaixo do arredondamento de ``F``, o teste pode não ser decidido, e o limite impede que o método fique
    dobrando ``\sigma`` sem fim. O limite não foi atingido em nenhuma execução dos experimentos. O
    código original não tinha esse limite (protocolo `:original`, `max_doublings = typemax(Int)`).

## Regras para σ após um passo aceito (Passo 6)

| `sigma_rule` | atualização após passo aceito no bloco ``j`` com parâmetro ``\sigma`` | no manuscrito |
| :--- | :--- | :--- |
| `:per_block` (padrão) | ``\sigma_j = \max\{1, \sigma/\rho\}``, demais blocos inalterados | regra (iii), usada nos experimentos, ``\rho = \sqrt2`` |
| `:global` | ``\sigma_\ell = \sigma`` para todo ``\ell`` (não decrescente) | regra (i), o método escalar [Amaral2026Flexible](@cite) |
| `:decrease` | ``\sigma_\ell = \max\{1, \sigma/\rho\}`` para todo ``\ell`` | regra (ii) |
| `:reset` | ``\sigma_\ell = 1`` para todo ``\ell`` | variante só bloco 0 reiniciada (S2.1) |

``\rho`` é `sigma_decrease` (padrão ``\sqrt2``), que deve estar em ``(1, 2]``, o intervalo das cotas de
complexidade do manuscrito; outro valor é recusado. `use_blocks = false` dá a **variante só bloco 0**: todo passo é conjunto, com o mesmo subproblema e o
mesmo teste, o que isola o efeito da decomposição.

## Testes de aceitação (`acceptance`)

- `:epsilon` (padrão): decréscimo ``\alpha\epsilon^2/(16\sigma)``, como no Algoritmo 1;
- `:mixed`: ``\min\{\alpha\epsilon^2/(16\sigma), \alpha\|s\|^2\}``, o teste do método escalar;
- `:sigma`: ``\alpha\sigma\|s\|^2``, os testes alternativos do manuscrito (Teorema 4.4); o piso das regras passa a
  ser ``\max\{1, (\max\{1, B\}+\theta)/2\}``.

## Opções de implementação que não mudam o método

| Opção | Padrão | Efeito |
| :--- | :--- | :--- |
| `reuse_gradients` | `true` | o Passo 7 monta ``\nabla F(x^k)`` com os gradientes parciais do Passo 3, calculados no mesmo ``x^k``: mesmos iterados, um gradiente equivalente a menos por iteração no bloco 0. O código original recalculava (`false`). |
| `max_doublings` | `30` | rejeições consecutivas do mesmo passo; ao exceder, um bloco próprio sai de ``C`` e o bloco 0 para com `:stagnation` (`numerical_discards`). O código original não tinha limite. Nunca atingido nos experimentos. |
| `numerical_safeguard` | `false` | retira um bloco quando o decréscimo previsto pelo modelo linear fica abaixo do arredondamento. |
| `difference_test` | `false` | testa ``F(x+s)-F(x)`` calculado diretamente ([`BCDMO.objectives_delta`](@ref)). |
| `stationarity_norm` | `:max` | `:euclidean` troca ``\|\cdot\|_\infty`` por ``\|\cdot\|_2`` em ``G_j``. |
| `measure_phases` | `false` | registra custo e tempo das iterações que chegam ao Passo 7 (bloco 0). |

Todas as opções estão em [`BCDOptions`](@ref); os contadores de uma execução, em [`BCDStats`](@ref).

## Parâmetros usados nos experimentos

``\alpha = 10^{-4}``, ``\theta = 1``, ``\sigma_0 = 1``, ``\epsilon = 10^{-2}`` (``10^{-3}`` na Tab. S1 e no FF1),
blocos cíclicos, regra `:per_block` com ``\rho=\sqrt2``. Os dois protocolos (código original e padrões atuais)
estão descritos em [Pipeline](../experiments/pipeline.md#Métodos-e-protocolos).
