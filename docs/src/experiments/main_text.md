# Experimentos do texto principal

Esta página segue a Seção 5 do manuscrito (implementação e experimentos numéricos). Para cada tabela, figura ou
número citado no texto, ela dá a tarefa que gera as execuções, as instâncias, os métodos e a análise que produz o
resultado (arquivos em `experiments/tables/`, sufixo `_<protocolo>`; rótulos em inglês). Todos os resultados vêm
do protocolo `:current`.

Configuração comum: ``\epsilon = 10^{-2}``, ``\alpha = 10^{-4}``, ``\theta = 1``, ``\sigma_0 = 1``, blocos cíclicos,
regra por bloco com ``\rho = \sqrt2``; Família 1 com ``r = 2`` e ``p_1 = p_2 = 1{,}5``, salvo indicação; medianas
sobre os pontos iniciais, incluindo as execuções que não atingiram a tolerância (asterisco nas tabelas).

Análises:

| Script | Saída |
| :--- | :--- |
| `analysis/tables.jl` | corpos das tabelas (`tab_regras`, `tab_sinteticas`, `tab_cauchy`, e as tabelas da seção [Fora do texto principal](@ref fora-do-texto)) |
| `analysis/profiles.jl` | Fig. 1 (`pp_convex_grad`, `pp_convex_time`) e `profiles_<protocolo>.txt`: frações citadas no texto e instâncias dos problemas em que cada método foi o mais barato ou ficou a mais de 4 vezes do melhor |
| `analysis/section5.jl` | `section5_<protocolo>.txt`: procedência, carga da máquina e status de todas as execuções e os números do texto que não estão nas tabelas (exemplo da introdução, razões entre as regras, participação do bloco 0, razões entre métodos, normas das colunas, dimensões das matrizes reais, tempos nas duas sessões, segunda ordem, execuções de 300 s) |
| `analysis/supplement.jl` | `supplement_<protocolo>.txt`, com a comparação dos pontos finais e as rejeições no Passo 6 com a perda do tipo Cauchy |

## 5.1 Implementação e métodos comparados

- Custos: gradientes equivalentes (`grad_evals`), passadas pela matriz (`matrix_passes`) e tempo (`elapsed`); ver
  [Medidas de custo](../method/costs.md).
- Tempo: oito execuções simultâneas, cada uma presa a um núcleo de desempenho (Intel i9-12900K) e com a álgebra
  linear em uma thread; `warm_up()` compila os métodos antes da primeira tarefa. Na Tab. 1, o tempo é o menor de 5
  repetições; nas demais, o de uma execução.
- **Repetição em outra sessão.** A tarefa `timing` (2680 execuções: todas as de `rules`, `competitors`, `real`,
  `nonconvex` e `columns`) repete, numa segunda sessão (`experiments/run_all.sh 2`), as execuções cujos tempos o texto
  compara, com os mesmos identificadores; não repete `cauchy_budget` (sintética não convexa com ``c = 1``).
  `section5.jl` (bloco "Sec. 5.1, repetition") compara, execução a execução, iterações, avaliações de ``F`` e
  gradientes equivalentes e lista as execuções que diferem: só as com ``n = 5000``, ``c = 1`` interrompidas pelo
  limite de tempo em ao menos uma das sessões, cujas contagens dependem da velocidade da execução.
- **Procedência e status.** `section5.jl` imprime, por tarefa, a procedência das execuções (commit, Julia, threads
  do BLAS, máquina, processador, datas) e a contagem de cada status (convergiu, limite de iterações, de avaliações ou
  de tempo, descartes numéricos), com os grupos em que alguma execução não convergiu.
- **Critério para os tempos.** Um método é dito mais rápido que outro quando sua mediana de tempo é menor nas duas
  sessões; caso contrário, os tempos são próximos. `section5.jl` imprime, para cada comparação do texto, a relação
  e as razões nas duas sessões. As tabelas trazem os tempos da primeira sessão.

## 5.2 Problemas-teste

Instâncias em [Problemas-teste](../method/problems.md); a matriz com colunas normalizadas e a matriz densa são a
instância `:conditioning` (tarefa `columns`, seção 5.4).

## 5.3 Uso do bloco 0 e regras de atualização de σ

### Tab. 1 `tab:regras`

- **Exemplo da introdução**: tarefa `intro` (instância `:intro`, ``f_i(x) = x_i + \|x\|^2/2``, ``n = 2``, blocos
  ``\{1\}`` e ``\{2\}``, ``x^0 = 0``; método `blocks`). `section5.jl`, bloco "Sec. 5.3, example of the Introduction": todos os passos
  aceitos estão no bloco 0 quando `block0_steps = iter` e não há descartes numéricos (os blocos próprios só saem de
  ``C`` no Passo 3).

- Tarefa `rules` (320 execuções). Instâncias: Família 1 com ``r = 2`` (construção (a), ``200\times50``, densidade
  0,1, blocos de 5); Família 1 com ``r = 3`` (construção (b), ``300\times50``, ``p = (1{,}5; 1{,}7; 1{,}9)``);
  Família 2 com ``\omega = 0`` e ``\omega = 1``. 20 pontos; `maxiter` ``2\cdot10^5``; tempo = mínimo de 5
  repetições.
- Métodos: `rule_i`, `rule_ii`, `blocks` (regra (iii)), `block0`.
- Colunas: problema, regra, iterações, avaliações de ``F``, gradientes equivalentes, passos no bloco 0, tempo
  (`tab_regras`). Razões entre as regras e tempos nas duas sessões: `section5.jl`, bloco "Sec. 5.3, rules".
- **Participação do bloco 0** (texto da seção): `section5.jl`, bloco "Sec. 5.3, share of block 0". Para o método por blocos com a
  regra por bloco e o modelo linear, execuções que atingiram a tolerância: medianas, por instância, da fração dos
  passos aceitos dados no bloco 0 e das frações dos gradientes, das passadas e do tempo gastas na fase do bloco 0
  (campos `block0_steps`, `grad_evals_block0`, `matrix_passes_block0`, `elapsed_block0`), em seis conjuntos
  (Tab. 1, sintéticas com ``n = 50`` e com ``n\ge1000``, matrizes reais nas construções (a) e (b), perda do tipo
  Cauchy).

## 5.4 Métodos que atualizam todas as variáveis

### Tab. 2 `tab:concorrentes`: matrizes sintéticas

- Tarefa `competitors`: sintéticas com ``n\in\{1000, 2000, 5000\}``, ``c\in\{0,1\}``, construção (a), 10 pontos;
  `maxiter` ``2\cdot10^5`` (``n = 1000``) ou ``3\cdot10^5``, `max_fevals` ``5\cdot10^7``, 1200 s por execução.
- Métodos: `blocks`, `block0`, `fs`, `fsbb` (as variantes `block0_rho2` e `block0_reset` da mesma tarefa entram
  na seção S2.1 do material suplementar).
- Colunas: gradientes e tempos dos quatro métodos (`tab_sinteticas`). Asterisco: alguma execução parou por tempo.
- Razões citadas no texto (gradientes e passadas em relação ao melhor concorrente, variante só bloco 0) e relações
  de tempo nas duas sessões: `section5.jl`, bloco "Sec. 5.4, synthetic matrices".

### Normas das colunas

- Tarefa `columns` (120 execuções, 10 pontos, limites de `competitors` com ``n = 1000``): a sintética com
  ``n = 1000``, ``c = 0`` como está e com as colunas normalizadas (instância `:conditioning` com
  `normalize = true`), e uma matriz densa ``2000\times1000`` com colunas de norma aproximadamente 1 e 10 blocos de
  tamanho 100 (`:conditioning` com `base = :uniform` e ``d = 1``), ambas com ``A_1 = A_2``; métodos `blocks`, `block0`, `fs`, `fsbb`.
- Razões citadas no texto: `section5.jl`, bloco "Sec. 5.4, column norms".
- Variantes da seção S2.1 (`block0_rho2`, `block0_reset`) contra o método por blocos e a variante só bloco 0, nas
  duas sessões: `section5.jl`, bloco "Sec. 5.4, synthetic matrices".

### Fig. 1 `fig:perfis-convexos`: perfis de desempenho

- `analysis/profiles.jl`, conjunto `convex`: 240 problemas (instância, ponto inicial), as nove matrizes reais na
  construção (a) com 20 pontos (tarefa `real`) e as seis sintéticas da Tab. 2 com 10 (tarefa `competitors`);
  métodos de primeira ordem `blocks`, `block0`, `fs`, `fsbb`; custo infinito se a execução não atinge a
  tolerância. Perfis [Dolan2002Benchmarking](@cite) em gradientes equivalentes e em tempo
  (`pp_convex_grad`, `pp_convex_time`); o script imprime a fração dos problemas em que cada método foi o mais
  barato, ficou a um fator 2 e a um fator 4 do melhor e atingiu a tolerância.

### Matrizes reais e modelo de segunda ordem

- Dimensões das matrizes reais e fração das linhas atingidas por cada bloco na construção (a):
  `experiments/matrices.jl` (`results/matrices/matrices.csv`); resumo em `section5.jl`, bloco "Sec. 5.4, real
  matrices (matrices.jl)".
- Tarefa `real`: as nove matrizes da SuiteSparse, construção (a), 20 pontos; sintéticas com ``n = 2000``,
  ``c\in\{0,1\}``, 10 pontos; `maxiter` ``3\cdot10^5``, `max_fevals` ``3\cdot10^6``. Métodos: `blocks` com os
  modelos `:linear` e `:hess`; `block0` com `:linear` e `:hess_total` (não em Franz8, ``n = 7176 > 5000``, nem
  nas sintéticas); `fs`; `fsbb`.
- Texto: gradientes em relação ao melhor concorrente, método mais rápido em cada sessão e, para o modelo de segunda
  ordem, razões de gradientes e relação de tempo com o modelo linear: `section5.jl`, bloco "Sec. 5.4, real
  matrices".

!!! note "Modelo de segunda ordem no bloco 0"
    Com `:hess` (`hessian_max_size = 2000`), o bloco 0 também usa a Hessiana comum densa quando ``n\le2000``
    (ch7-8-b2, Franz7, sintéticas com ``n = 2000``), como diz a Seção 5.5 do manuscrito.

## 5.5 Tab. 3 `tab:naoconvexo`: problemas não convexos

- Tarefa `nonconvex`: perda do tipo Cauchy na construção (b) das nove matrizes reais (10 pontos) e da sintética com
  ``n = 2000``, ``c = 0`` (5 pontos); `maxiter` ``3\cdot10^5``, `max_fevals` ``3\cdot10^6``. A mesma tarefa roda
  as matrizes reais com a perda convexa (ver [Fora do texto principal](@ref fora-do-texto)).
- Métodos: `blocks` (`:linear`, `:hess`), `block0`, `fsbb`.
- Colunas: gradientes e tempos dos quatro métodos e mediana das duplicações no Passo 5 dos blocos de segunda ordem
  (`tab_cauchy`).
- Texto:
  - gradientes em relação ao melhor de `block0` e `fsbb`, relação de tempo com FS-BB nas duas sessões, método mais
    rápido e segunda ordem: `section5.jl`, bloco "Sec. 5.5, Cauchy loss";
  - **"378 das 380 comparações"**: `supplement.jl` (bloco "Sec. 5.5, Cauchy"). Para cada ponto inicial, os valores
    finais de ``F`` dos métodos por blocos de primeira e de segunda ordem são comparados com os da variante só
    bloco 0 e com os de FS-BB (quatro pares, nove matrizes reais mais a sintética: ``4\times95 = 380``). A
    diferença relativa entre dois pontos é ``\max_i|a_i-b_i|/\min(a_i,b_i)``;
  - rejeições no Passo 6 por execução: medianas de `doublings − doublings_step5` (`supplement.jl`);
  - sintética com ``c = 1``: tarefa `cauchy_budget`, os quatro métodos por 300 s a partir de 3 pontos
    (`maxiter` ``10^8``, `max_fevals` ``10^9``); status e ``G`` final em `section5.jl` (bloco "Sec. 5.5, Cauchy loss,
    synthetic n = 2000, c = 1"); ``G`` e ``F`` finais e dominância entre os pontos finais em `supplement.jl`
    (bloco "Sec. 5.5, Cauchy, synthetic c = 1"). Essas execuções terminam por tempo, de modo que suas contagens dependem da
    máquina.

## 5.6 Síntese

Sem números novos: resume os resultados das seções anteriores.

## [Fora do texto principal](@id fora-do-texto)

As tabelas e as figuras abaixo continuam sendo geradas a partir das mesmas execuções, mas não aparecem na Seção 5
do manuscrito. Parte delas entra no [material suplementar](supplementary.md).

| Arquivo | Conteúdo | Tarefas |
| :--- | :--- | :--- |
| `tab_escalas` | sintéticas com ``n = 50`` e ``c\in\{0; 0{,}5; 1; 1{,}5\}`` e com ``n\ge1000``: ``L/\bar L``, gradientes e tempo da regra por bloco, gradientes da regra (ii), gradientes e tempo da variante só bloco 0 | `scales`, `competitors`, `indicator.jl` |
| `tab_concorrentes`, `tab_concorrentes-tempo` | sintéticas com ``n\ge1000``: gradientes e passadas pela matriz dos quatro métodos; tempos | `competitors` |
| `tab_grad`, `tab_tempo` | matrizes reais e sintéticas com ``n = 2000``: ``L/\bar L``, gradientes e tempos de blocos e da variante só bloco 0 com os dois modelos, FS e FS-BB | `real` |
| `tab_naoconvexo`, `tab_naoconvexo-tempo` | construção (b): gradientes e tempos com a perda convexa e com a perda do tipo Cauchy | `nonconvex` |
| `dispersao_indicador_global` | razão entre as medianas de gradientes (blocos / só bloco 0) contra ``L/\bar L`` | `scales`, `competitors`, `real`, `nonconvex`, `indicator.jl` |
| `pp_cauchy_grad`, `pp_cauchy_time` | perfis de desempenho dos 95 problemas com a perda do tipo Cauchy (conjunto `cauchy` de `profiles.jl`) | `nonconvex` |
