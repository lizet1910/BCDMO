# Pipeline

Cada experimento é uma lista de **tarefas**; uma tarefa é uma execução de um método, a partir de um ponto inicial,
numa instância. O executor (`runner.jl`) roda as tarefas de um arquivo em processos paralelos e grava uma linha de
CSV por execução; as análises leem os CSV e geram as tabelas e as figuras. Nada é calculado nas análises além de
estatísticas.

```
experiments/
  Project.toml, Manifest.toml   ambiente (BCDMO pelo caminho, Plots)
  common.jl      pontos iniciais, mediana e quartis, CSV, procedência, mktask
  instances.jl   instâncias (kind = :synthetic, :real, :family1_r3, :linear_power, :ff1, :scalarized, ...)
  methods.jl     métodos, protocolos, run_method, RUN_FIELDS
  runner.jl      julia --project=experiments experiments/runner.jl <tarefa> [w nw]
  tasks/         um arquivo por experimento; cada um define tasks()
  indicator.jl   L/L̄ das instâncias (e o indicador local)
  time_profile.jl  composição do tempo (S1.4)
  analysis/      summaries.jl, tables.jl, profiles.jl e section5.jl (texto principal), supplement.jl,
                 validation.jl
  matrices.jl    dimensões das matrizes reais e linhas atingidas por bloco
  run_all.sh     lançamento das duas sessões (taskset, um processo por núcleo)
  results/<tarefa>/w<w>_<protocolo>.csv    execuções (um arquivo por processo)
  results/validation/    execuções da validação (protocolo `:original`, `tasks/validation.jl`)
  results/indicator/     indicator.csv e indicator_local.csv (indicator.jl)
  results/matrices/      matrices.csv (matrices.jl)
  results/time_profile/  time_profile_<protocolo>.csv (time_profile.jl)
  results/load/          carga da máquina em cada sessão (run_all.sh)
  logs/                  registros de run_all.sh (fora do controle de versão)
  tables/        corpos das tabelas em LaTeX, figuras, relatório em texto
```

## Instâncias

Uma instância é uma `NamedTuple` (por exemplo, `(kind=:real, name="Franz5", construction=:b, loss=:cauchy,
model=:hess)`); `instance(spec, k)` constrói o problema uma vez por processo e devolve `(P, blocks, x0)` com o
``k``-ésimo ponto inicial. Os tipos e seus campos estão documentados no cabeçalho de `instances.jl`:

| kind | instância |
| :--- | :--- |
| `:synthetic` | matriz sintética de tamanho ``n`` (tabela em [Problemas-teste](../method/problems.md)), escala dos blocos ``c``, construção (a), (b) ou `:different` |
| `:family1_r3` | Família 1, ``r = 3``, construção (b) de uma matriz ``300\times50``, ``p = (1{,}5; 1{,}7; 1{,}9)`` |
| `:real` | matriz da SuiteSparse, construção (a) ou (b), ``q = 10`` |
| `:linear_power` | Família 2 com sobreposição ``\omega`` |
| `:intro` | exemplo da introdução: ``f_i(x) = x_i + \|x\|^2/2``, ``n = 2``, blocos ``\{1\}`` e ``\{2\}``, ``x^0 = 0`` |
| `:ff1` | FF1 com ``n = 1000`` e pontos iniciais espalhados ao longo do conjunto de Pareto |
| `:scalarized` | soma ponderada de outra instância, com o ``k``-ésimo peso |
| `:conditioning` | ``A_1 = A_2``: sintética com ``n = 1000`` (`base = :synthetic`, `normalize` normaliza as colunas) ou matriz de acoplamento ``2000\times1000`` de densidade ``d`` com colunas multiplicadas por ``10^{s u_c}`` (`base = :uniform`); usada em `columns` |
| `:coupling`, `:gaussian` | acoplamento entre blocos e matrizes gaussianas densas; definidas em `instances.jl`, sem uso nas tarefas atuais |

Campos comuns: `p` (expoente da Família 1, padrão 1,5), `loss` (`:power`, `:cauchy`), `model` (`:linear`; `:hess`, Hessiana comum truncada nos blocos com
até 2000 coordenadas; `:hess_total`, até 5000), `x0_seed`.

**Pontos iniciais.** ``x^0_k`` é o ``k``-ésimo de uma sequência sorteada com `MersenneTwister(3)`:
``x^0_k\sim N(0,I)``, dividido componente a componente pelas escalas dos blocos nas matrizes sintéticas escaladas
(para que as variáveis escaladas tenham ordem de grandeza comparável). O ``k``-ésimo ponto não depende de quantos
pontos são sorteados, e todos os métodos usam os mesmos pontos.

## Métodos e protocolos

`methods.jl` fixa todos os parâmetros de todos os métodos (tabela em
[Métodos comparados](../method/steepest_descent.md)). Dois protocolos diferem só em detalhes de implementação que
mudam contagens, não os métodos:

| | `:current` (padrões do pacote) | `:original` (código original, `f57f7eb`) |
| :--- | :--- | :--- |
| `reuse_gradients` | `true` | `false` |
| `max_doublings` | 30 | sem limite |
| FS-BB `memory` | 10 (``\min(k,10)+1`` valores) | 9 (os últimos 10 valores) |

O protocolo de um arquivo de tarefas vem da variável de ambiente `BCDMO_PROTOCOL` (padrão `current`; `tasks/validation.jl`
usa sempre `:original`); ele faz
parte do identificador de cada execução, de modo que execuções dos dois protocolos podem dividir a mesma pasta de
resultados.

## Executor

```bash
BCDMO_PROTOCOL=original julia --project=experiments experiments/runner.jl rules 3 8
```

roda as tarefas ``i`` de `tasks/rules.jl` com `mod1(i, 8) == 3` (processo 3 de 8; os processos são numerados de 1 a 8) e acrescenta as linhas em
`results/rules/w3_original.csv` (sufixo: o protocolo das tarefas; `w3.csv` se o arquivo misturar protocolos). Pode ser retomado: tarefas já gravadas no arquivo são puladas. Cada linha tem o
identificador, a tarefa, o rótulo da instância, ``k``, método, protocolo, ``\epsilon``, norma, os campos `RUN_FIELDS` de
[`BCDStats`](@ref) (status, iter, fevals, grad\_evals, matrix\_passes, block0\_steps, doublings, doublings\_step5,
numerical\_discards, max\_residual, os custos do bloco 0, Gfinal, σfinal), ``F`` no ponto final, o tempo (mínimo
sobre `reps` repetições; as contagens vêm da primeira), `reps` e a procedência (commit, com o sufixo `+mod` se havia arquivos versionados alterados sem commit fora de `experiments/results/`, versão do Julia, threads do
BLAS, máquina, processador, data). Antes da primeira tarefa, `warm_up()` compila os métodos.

## Análises

```bash
julia --project=experiments experiments/analysis/tables.jl current      # tabelas do texto principal
julia --project=experiments experiments/analysis/profiles.jl current    # perfis de desempenho (Fig. 1)
julia --project=experiments experiments/analysis/section5.jl current    # números do texto da Seção 5
julia --project=experiments experiments/analysis/supplement.jl current  # material suplementar
```

Argumento: o protocolo (`current` para os resultados do manuscrito). Os rótulos das tabelas e das figuras são em inglês. `summaries.jl` agrupa as execuções de uma
tarefa pelo identificador sem o ponto inicial e calcula medianas (média dos dois valores centrais quando o número é
par), quartis (interpolação linear, tipo 7), o número de execuções que convergiram e o maior resíduo; grava
`results/<tarefa>/summary_<protocolo>.csv`. As medianas incluem as execuções que não convergiram (marcadas com
asterisco nas tabelas), salvo indicação em contrário. As tabelas são gravadas como corpos em LaTeX (entre
`\midrule` e `\bottomrule`), com os números formatados como no manuscrito.
