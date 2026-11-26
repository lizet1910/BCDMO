# Experimentos do texto principal

Configuração comum: ``\epsilon = 10^{-2}``, ``\alpha = 10^{-4}``, ``\theta = 1``, ``\sigma_0 = 1``, blocos cíclicos,
regra por bloco com ``\rho = \sqrt2``; Família 1 com ``r = 2`` e ``p_1 = p_2 = 1{,}5``, salvo indicação; medianas
sobre os pontos iniciais. Cada seção dá a pergunta, o arquivo de tarefas, as instâncias, os métodos e as colunas da
tabela gerada por `analysis/tables.jl` (arquivo `tables/<nome>_<protocolo>.tex`).

## Tab. 1 `tab:regras`: regras para σ e uso do bloco 0

*Com que frequência o bloco 0 é usado, e qual regra para σ funciona melhor?*

- Tarefa `rules` (320 execuções). Instâncias: Família 1 com ``r = 2`` (construção (a), ``200\times50``, densidade
  0,1, blocos de 5); Família 1 com ``r = 3`` (construção (b), ``300\times50``, ``p = (1{,}5; 1{,}7; 1{,}9)``);
  Família 2 com ``\omega = 0`` e ``\omega = 1``. 20 pontos; `maxiter` ``2\cdot10^5``; tempo = mínimo de 5
  repetições.
- Métodos: `rule_i`, `rule_ii`, `blocks` (regra (iii)), `block0`.
- Colunas: problema, regra, iterações, avaliações de ``F``, gradientes equivalentes, passos no bloco 0, tempo
  (`tab_regras`). Quartis dos gradientes na Tab. S3.

## Tab. 2 `tab:escalas`: escalas heterogêneas entre blocos

*A regra por bloco ajuda quando os blocos têm escalas diferentes?*

- Tarefa `scales`: sintéticas com ``n = 50`` e ``c \in \{0; 0{,}5; 1; 1{,}5\}`` (20 pontos, 5 repetições) para
  `blocks`, `rule_ii` e `block0`; regra (ii) com ``n = 1000``, ``c\in\{0,1\}`` (10 pontos). As linhas com
  ``n\ge1000`` de `blocks` e `block0` vêm da tarefa `competitors`; ``L/\bar L``, de `indicator.jl`.
- Colunas: ``n``, ``c``, ``L/\bar L``, gradientes e tempo da regra por bloco, gradientes da regra (ii),
  gradientes e tempo da variante só bloco 0 (`tab_escalas`).

## Tab. 3 e 4 `tab:concorrentes`: métodos que atualizam todas as variáveis

*Em que problemas a decomposição em blocos compensa?*

- Tarefa `competitors`: sintéticas com ``n\in\{1000, 2000, 5000\}``, ``c\in\{0,1\}``, construção (a), 10 pontos;
  `maxiter` ``2\cdot10^5`` (``n = 1000``) ou ``3\cdot10^5``, `max_fevals` ``5\cdot10^7``, 1200 s por execução.
- Métodos: `blocks`, `block0`, `fs`, `fsbb`; para a S2.1, também `block0_rho2` e `block0_reset` (``n\le2000``) e
  `block0_reset` com ``n = 5000`` (a variante só bloco 0 com menor mediana de gradientes em ``n = 2000``,
  ``c = 1``).
- Colunas: Tab. 3, gradientes e passadas pela matriz dos quatro métodos (`tab_concorrentes`); Tab. 4, tempos
  (`tab_concorrentes-tempo`). Asterisco: alguma execução parou por `maxiter` ou por tempo.

## Tab. 5 e 6 `tab:grad`, `tab:tempo`: matrizes reais e modelos de segunda ordem

*As conclusões se mantêm nas matrizes reais e com modelos de segunda ordem?*

- Tarefa `real`: as nove matrizes da SuiteSparse, construção (a), 20 pontos; sintética com ``n = 2000``,
  ``c\in\{0,1\}``, 10 pontos; `maxiter` ``3\cdot10^5``, `max_fevals` ``3\cdot10^6``.
- Métodos: `blocks` com os modelos `:linear` e `:hess`; `block0` com `:linear` e `:hess_total` (não em Franz8,
  ``n = 7176 > 5000``, nem nas sintéticas); `fs`; `fsbb`.
- Colunas: matriz, ``L/\bar L``, gradientes dos seis métodos (`tab_grad`); tempos (`tab_tempo`).

!!! note "Modelo de segunda ordem no bloco 0"
    Com `:hess` (`hessian_max_size = 2000`), o bloco 0 também usa a Hessiana comum densa quando ``n\le2000``
    (ch7-8-b2, Franz7, sintética com ``n = 2000``). O manuscrito não diz isso.

## Tab. 7 e 8 `tab:naoconvexo`: problemas não convexos

*As conclusões se mantêm com objetivos não convexos?*

- Tarefa `nonconvex`: construção (b) nas nove matrizes reais, com a perda convexa e com a perda de Cauchy
  (10 pontos), e a sintética com ``n = 2000``, ``c = 0``, com a perda de Cauchy (5 pontos); `maxiter`
  ``3\cdot10^5``, `max_fevals` ``3\cdot10^6``.
- Métodos: `blocks` (`:linear`, `:hess`), `block0`, `fsbb`.
- Colunas: matriz, gradientes dos quatro métodos com a perda convexa e com a perda de Cauchy, mediana das
  duplicações no Passo 5 dos blocos de segunda ordem com a perda de Cauchy (`tab_naoconvexo`); tempos
  (`tab_naoconvexo-tempo`).
- Afirmações do texto da seção, geradas por `analysis/supplement.jl` (`supplement_<protocolo>.txt`):
  - **"358 das 360 comparações"**: para cada ponto inicial, os valores finais de ``F`` dos métodos por blocos de
    primeira e de segunda ordem são comparados com os da variante só bloco 0 e com os de FS-BB (quatro pares; nove
    matrizes reais mais a sintética: 95 + 85 + 95 + 85 = 360). A diferença relativa entre dois pontos é
    ``\max_i|a_i-b_i|/\min(a_i,b_i)``.
  - Rejeições no Passo 6 por execução: medianas de `doublings − doublings_step5`.
  - Sintética com ``c = 1`` e perda de Cauchy: tarefa `cauchy_budget`, os quatro métodos (`blocks` de primeira e
    de segunda ordem, `block0`, `fsbb`) por 300 s a partir de 3 pontos (`maxiter` ``10^8``, `max_fevals`
    ``10^9``); o relatório dá o ``G`` e o ``F`` finais e a dominância entre todos os pares de pontos finais. Essas
    execuções terminam por tempo, de modo que suas contagens dependem da máquina.

## Fig. 1 `fig:dispersao`: quando os blocos compensam

Razão entre as medianas de gradientes (blocos / só bloco 0, ambos com o modelo linear) contra ``L/\bar L``, para as
sintéticas (``n = 50`` de `scales`, ``n\ge1000`` de `competitors`), as matrizes reais na construção (a) (`real`) e
na (b) (`nonconvex`, perdas convexa e de Cauchy) e a sintética com a perda de Cauchy. ``L/\bar L`` vem de
`indicator.jl` (construção (b): média sobre ``A_1, A_2``). Gerada por `tables.jl`
(`dispersao_indicador_global_<protocolo>.pdf`).
