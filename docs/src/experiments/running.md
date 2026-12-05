# Execução

## Ordem

Os resultados do manuscrito foram gerados, num clone git do repositório (para que cada linha de CSV grave o commit),
por

```bash
experiments/run_all.sh 1    # primeira sessão: indicadores, matrices.jl, time_profile.jl e todos os arquivos de tarefas
experiments/run_all.sh 2    # segunda sessão: tarefa timing (repetição das execuções cronometradas, Seção 5.1)
```

O script roda um processo por núcleo, cada um preso ao seu núcleo com `taskset` (variável `CPUS`; padrão: os oito
núcleos de desempenho de um i9-12900K), com a álgebra linear em uma thread, e grava os registros em
`experiments/logs/` (fora do controle de versão). Cada sessão só começa depois que a carga média da máquina (5 min) fica abaixo de 1 por 10 minutos (`WAIT_IDLE=0` desliga a espera) e, enquanto roda, grava a cada minuto a carga e os processos de outros usuários acima de 20% de CPU em `experiments/results/load/session<1|2>.txt` (resumo em `section5.jl`). A primeira sessão roda, nesta ordem: `indicator.jl` (que baixa as
matrizes reais na primeira vez); `indicator.jl local`, `time_profile.jl` e `matrices.jl` em paralelo; e as tarefas
`rules`, `scales`, `competitors`, `real`, `nonconvex`, `columns`, `intro`, `real_eps3`, `sensitivity`,
`acceptance`, `family2`, `fronts` e `cauchy_budget`, cada uma com todos os processos. Depois, as análises:

```bash
J="julia --project=experiments"
$J experiments/analysis/tables.jl current
$J experiments/analysis/profiles.jl current
$J experiments/analysis/section5.jl current
$J experiments/analysis/supplement.jl current
```

Uma tarefa isolada roda com `$J experiments/runner.jl <tarefa> <w> <nw>` (ver [Pipeline](pipeline.md)).

## Custo

Tempo de CPU dos experimentos originais (soma dos tempos nos CSV, máquina dos autores, uma thread). Na máquina de
validação (Intel i9-12900K), os tempos ficaram entre 0,6 e 1,2 vez estes.

| Tarefa | Execuções | Tempo |
| :--- | :--- | :--- |
| `rules` (Tab. 1) e `scales` com ``n = 50``, 5 repetições | 560 × 5 | ≈ 2 200 s |
| `scales`, regra (ii) com ``n = 1000`` | 60 | 1 140 s |
| `competitors` (Tab. 2 e S2.1) | 340 | 47 935 s |
| `real`, matrizes reais (Fig. 1) | 1 060 | 3 168 s |
| `real`, sintética com ``n = 2000`` | 100 | 9 539 s |
| `real_eps3` (Tab. S1) | 900 | 3 029 s |
| `nonconvex` (Tab. 3) | 740 | 20 806 s |
| `cauchy_budget` | 12 | 3 600 s |
| `columns` (Seção 5.4)¹ | 120 | ≈ 120 s |
| `timing` (repetição da Seção 5.1)¹ | 2 680 | ≈ 80 000 s² |
| `fronts`, `sensitivity`, `acceptance`, `family2`, `time_profile`, indicadores | ≈ 4 000 | ≈ 5 500 s |
| **Total** | | **≈ 180 000 s ≈ 50 h** |

¹ Tarefas acrescentadas na revisão; tempo na máquina de validação.
² Soma das tarefas repetidas (`rules`, `competitors`, `real`, `nonconvex`, `columns`).

As execuções mais caras são as de FS e da variante só bloco 0 reiniciada com ``n = 5000``, ``c = 1`` (cerca de
11 500 s cada) e as dos métodos por blocos de segunda ordem com a perda de Cauchy (cerca de 16 min cada).

## Testes

`julia --project=. -e 'using Pkg; Pkg.test()'` roda os testes de unidade e compara as contagens exatas de 22
execuções pequenas com `test/count_reference.jl` (regenerado por `test/generate_counts.jl` depois de uma mudança
deliberada do método).
