# Experimentos do material suplementar

Gerados por `analysis/supplement.jl` em `tables/` (sufixo `_<protocolo>`; rótulos em inglês). As células
"mediana [q1; q3]" usam quartis com interpolação linear sobre todas as execuções do grupo. A numeração segue o
material suplementar da versão submetida do manuscrito; Tab. 1–3 são as tabelas da Seção 5, e as tabelas fora do
texto principal são indicadas pelo nome do arquivo (ver [Experimentos do texto principal](main_text.md)).

## Tabelas a partir das execuções do texto principal

| Tabela | Conteúdo | Tarefa de origem | Observações |
| :--- | :--- | :--- | :--- |
| S3 | gradientes da Tab. 1, mediana [q1; q3] | `rules` | colunas (i), (ii), (iii), só bloco 0 |
| S4 | gradientes de `tab_escalas` e da Tab. 2, mediana [q1; q3]: blocos, regra (ii), só bloco 0, FS, FS-BB | `scales`, `competitors` | "--" onde não foi rodado |
| S5 | gradientes de `tab_grad`, mediana [q1; q3] | `real` | matrizes reais: só execuções que convergiram |
| S7 | gradientes de `tab_naoconvexo`, mediana [q1; q3] | `nonconvex` | |
| S8 | blocos de primeira e de segunda ordem: iterações, passos no bloco 0, rejeições no Passo 6 por iteração (mediana sobre as execuções de `(doublings − doublings_step5)/iter`), duplicações no Passo 5 | `real`, `real_eps3`, `nonconvex` | seções "Real, (a)" (`tab_grad`), "Real, (a), ``\epsilon = 10^{-3}``" (Tab. S1), "(b), convex" (`tab_naoconvexo`) e "(b), Cauchy-type" (Tab. 3) |
| S9 | avaliações de ``F`` por iteração (mediana sobre as execuções de `fevals/iter`) | `real` | matrizes reais: só execuções que convergiram |
| S10 | passadas pela matriz (mediana) nas matrizes reais | `real` | só execuções que convergiram; o código original as calculava numa rodada separada |

## Tab. S1 e S6: tolerância ``10^{-3}``

Tarefa `real_eps3`: as nove matrizes reais, construção (a), 20 pontos, ``\epsilon = 10^{-3}``; `blocks` (`:linear`,
`:hess`), `block0`, `fs`, `fsbb` (900 execuções). S1: medianas de gradientes e de tempos; S6: gradientes, mediana
[q1; q3].

## Tab. S2 e Fig. S3: frentes de Pareto e métricas

Tarefa `fronts`. Em cada caso, o Algoritmo 1 (`blocks`), a variante só bloco 0, FS-BB e a soma ponderada (o
Algoritmo 1 aplicado a ``\sum_iw_if_i``, um problema com ``r = 1``, a partir dos mesmos pontos iniciais, com o
``k``-ésimo peso para o ``k``-ésimo ponto); ``\epsilon = 10^{-2}``, `maxiter` ``3\cdot10^5``.

| Caso | Instância | Pesos / pontos |
| :--- | :--- | :--- |
| F1 | Família 1, ``r = 2``, construção (a), ``200\times50`` | ``(t, 1-t)``, 100 |
| F2 | Família 1, ``r = 3``, construção (b), ``300\times50`` | grade ``(a, b, h-a-b)/h``, ``h = 19``, 210 |
| F3 | perda do tipo Cauchy, ``200\times50``, construção (b) | 100 |
| F4 | Franz5, construção (b) | 100 |
| F5 | Franz5, construção (b), perda do tipo Cauchy | 100 |
| F6 | FF1 [Fonseca1995Overview](@cite), ``n = 1000``, 20 blocos de 50, ``\epsilon = 10^{-3}`` | 100 pontos ``x^0_k = \xi_ka + 0{,}3z_k/\sqrt n``, com ``\xi_k`` igualmente espaçados em ``[-1{,}5; 1{,}5]`` |

No FF1, longe do conjunto de Pareto, ``F\approx(1,1)`` é quase constante, e um ponto inicial distante seria aceito
como ``\epsilon``-estacionário sem nenhuma iteração; por isso os pontos são espalhados ao longo do conjunto de
Pareto ``\{ta\}``.

Métricas (`front_metrics`): as frentes dos quatro métodos são normalizadas para ``[0,1]`` na união; para cada
método, o número de pontos não dominados, a pureza (fração dos seus pontos no conjunto não dominado da união), as
medidas de espalhamento ``\Gamma`` e ``\Delta`` de [Custodio2011Direct](@cite) e o hipervolume com ponto de
referência ``1{,}1``. `tab_S2_metrics`: caso, método, execuções que convergiram, pontos não dominados, pureza,
``\Gamma``, ``\Delta``, hipervolume, total de gradientes, tempo total. Fig. S3 (`fig_S3_ff1`): pontos não dominados
dos quatro métodos no FF1 e a frente exata.

## Fig. S1: perfis de desempenho

Perfis [Dolan2002Benchmarking](@cite) de gradientes e de tempo nas matrizes reais de `tab_grad` (problema =
(matriz, ponto inicial), 180 problemas; seis métodos; uma execução que não convergiu, ou que não foi rodada, conta
como falha). `fig_S1_grad`, `fig_S1_time`; o relatório dá, para cada método, a fração de problemas com razão 1, com
razão até 2 e finita (S2.3).

## Fig. S2: frentes da Família 1 (S3.1)

Tarefa `fronts` (casos `S2_r2`, `S2_r3`), só o Algoritmo 1: ``r = 2``, construção (a), 100 pontos, `maxiter`
``5\cdot10^5``; ``r = 3``, construção (b), 200 pontos, `maxiter` ``2\cdot10^5``. Pontos não dominados; em
``r = 3``, cores dadas por ``f_3`` (limites nos quantis de 2% e 98%). O relatório dá as medianas de iterações, de
avaliações e de passos no bloco 0, a razão entre as **somas** de passos no bloco 0 e de iterações e o maior resíduo
da condição (7) (S1.1).

## S1.2: escolha de ρ

Tarefa `sensitivity`: regra por bloco com ``\rho = \sqrt2`` (`blocks`) e com ``\rho = 2`` (`blocks_rho2`) nos quatro
problemas da Tab. 1 (20 pontos), nas sintéticas com ``n = 1000``, ``c\in\{0,1\}`` (10 pontos) e em ch6-6-b3 e
Franz5, construção (a) (10 pontos); `maxiter` ``3\cdot10^5``. O material suplementar original tinha também uma
regra "σ/2 após dois sucessos", que não está mais no código.

## S1.3: testes de aceitação

Tarefa `acceptance`: `blocks` (teste do Passo 6), `blocks_mixed` (teste misto) e `blocks_sigma` (teste com
``\sigma\|s\|^2``) nos quatro problemas da Tab. 1, 20 pontos, `maxiter` ``2\cdot10^5``.

## S1.4: composição do tempo

`time_profile.jl`: os laços do Algoritmo 1 (regra por bloco, modelo linear), da variante só bloco 0 e de FS-BB, reescritos com cronômetros
em torno das mesmas funções do pacote, em ch7-8-b2, Franz5 e Franz9 (construção (a), 3 pontos) e na sintética com
``n = 2000``, ``c = 1`` (1 ponto). Componentes: gradientes, medida ``G``, subproblema, avaliação de ``F``, cópia do
ponto tentativo, atualização dos resíduos e o restante. Antes do primeiro ponto de cada instância, o script confere
que o laço cronometrado faz as mesmas iterações que [`bcdmo`](@ref). Saída
`results/time_profile/time_profile_<protocolo>.csv`; o relatório dá a mediana da fração de cada componente.

## S1.5: Família 2

Tarefa `family2`: o Algoritmo 1 na Família 2 com ``\omega\in\{0; 0{,}05; 0{,}1; 0{,}25; 0{,}5; 0{,}75; 1\}``,
10 pontos sorteados com **semente 2**, `maxiter` ``5\cdot10^4``. O relatório dá a fração de passos no bloco 0
(soma, sobre as execuções, dos passos no bloco 0 dividida pela soma das iterações).

## S2.1, S2.2 e S2.5

- S2.1: as variantes só bloco 0 com ``\rho = 2`` e reiniciada, da tarefa `competitors`.
- S2.2: razão entre as medianas de gradientes de FS e de FS-BB em `tab_grad`.
- S2.5: `indicator.jl local`: ``L/\bar L`` de ``W(x)^{1/2}A_i``, com ``W(x)`` a derivada segunda truncada da perda
  por linha, média sobre os objetivos, no primeiro ponto inicial e no ponto final de uma execução do Algoritmo 1
  (primeira ordem), nas construções (a) e (b) e na perda do tipo Cauchy em (b); e a mediana das duplicações por
  iteração dos blocos de primeira ordem na construção (b).
