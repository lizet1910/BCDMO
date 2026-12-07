# Execução

## Ordem

Os resultados do manuscrito foram gerados, num clone git do repositório (para que cada linha de CSV grave o commit),
por

```bash
experiments/run_all.sh 1    # primeira sessão: indicadores, matrices.jl, time_profile.jl e todos os arquivos de tarefas
experiments/run_all.sh 2    # segunda sessão: tarefa timing (repetição das execuções cronometradas, Seção 5.1)
```

O script é para Linux (`taskset`, `/proc/loadavg`); em outros sistemas, rode as tarefas com o executor (abaixo).
Variáveis de ambiente: `CPUS` (núcleos, um processo em cada; padrão: os oito núcleos de desempenho de um
i9-12900K), `JULIA` (padrão `julia`), `BCDMO_PROTOCOL` (padrão `current`) e `WAIT_IDLE` (abaixo). O script roda um
processo por núcleo, cada um preso ao seu núcleo com `taskset`, com a álgebra linear em uma thread, e grava os registros em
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

## Validação

A validação compara as tarefas refeitas com o protocolo `:original` com os CSV do código original (`resultados/`):
uma amostra do texto principal (tarefa `validation`) e as tarefas do material suplementar. Terceira sessão:

```bash
experiments/run_all.sh 3    # protocolo :original: time_profile.jl e as tarefas validation, real_eps3, fronts,
                            # sensitivity, acceptance, family2 e cauchy_budget
$J experiments/analysis/validation.jl > experiments/results/validation/val_report.txt
$J experiments/analysis/validation_supplement.jl > experiments/results/validation/sup_report.txt
```

Rodada: commit `5c32eba`, mesma máquina e mesma configuração da rodada do manuscrito, 5 180 execuções em cerca de
25 min. Resultados em [Validação](../results/validation.md).

## Custo

Rodada dos resultados do manuscrito: commit `7d7a649`, Julia 1.13.1, Intel i9-12900K, oito processos presos aos
núcleos de desempenho, álgebra linear em uma thread. *Soma*: soma dos tempos gravados nos CSV (sem compilação; nas
execuções com 5 repetições, o mínimo delas). *Parede*: tempo decorrido da tarefa com os oito processos.

| Tarefa | Execuções | Soma | Parede |
| :--- | :--- | ---: | ---: |
| indicadores, `matrices.jl`, `time_profile.jl` | | | 140 s |
| `rules` (Tab. 1), 5 repetições | 320 | 109 s | 130 s |
| `scales` (5 repetições com ``n = 50``) | 240 + 20 | 327 s | 123 s |
| `competitors` (Tab. 2 e S2.1) | 340 | 31 650 s | 4 613 s |
| `real` (Fig. 1; matrizes reais e sintética com ``n = 2000``) | 1 060 + 100 | 7 673 s | 1 735 s |
| `nonconvex` (Tab. 3) | 740 | 10 158 s | 1 636 s |
| `columns` (Seção 5.4) | 120 | 122 s | 30 s |
| `intro` (Seção 5.3) | 1 | 0 s | 12 s |
| `real_eps3` (Tab. S1) | 900 | 1 719 s | 239 s |
| `sensitivity` | 240 | 152 s | 37 s |
| `acceptance` | 240 | 6 s | 14 s |
| `family2` | 70 | 1 s | 12 s |
| `fronts` | 3 140 | 1 720 s | 259 s |
| `cauchy_budget` | 12 | 3 460 s | 611 s |
| **Sessão 1** | 7 543 | 57 097 s | **9 591 s** |
| `timing` (sessão 2, repetição da Seção 5.1) | 2 680 | 48 546 s | **7 165 s** |
| **Total** | 10 223 | **≈ 105 600 s ≈ 29 h** | **≈ 4 h 40 min** |

Fora isso, cada sessão espera a máquina ficar ociosa (seção [Ordem](#Ordem)).

As execuções mais caras são as de FS e da variante só bloco 0 reiniciada com ``n = 5000``, ``c = 1`` (medianas de
1 162 s e 723 s; 4 e 2 das 10 param no limite de 1200 s) e as dos métodos por blocos de segunda ordem com a perda do tipo
Cauchy em Franz8 (mediana de 486 s, até 689 s); `cauchy_budget` roda cada método por até 300 s.

## Testes

`julia --project=. -e 'using Pkg; Pkg.test()'` roda os testes de unidade e compara as contagens exatas de 22
execuções pequenas com `test/count_reference.jl` (regenerado por `test/generate_counts.jl` depois de uma mudança
deliberada do método).
