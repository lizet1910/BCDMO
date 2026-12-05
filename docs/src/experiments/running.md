# Execução

## Ordem

```bash
cd BCDMO
export BCDMO_PROTOCOL=current        # ou original, para reproduzir o código original
J="julia --project=experiments"
$J experiments/indicator.jl          # L/L̄ (results/indicator/indicator.csv)
$J experiments/indicator.jl local    # indicador local (S2.5), 30 execuções
for t in rules scales competitors real nonconvex columns real_eps3 sensitivity acceptance family2 fronts cauchy_budget \
         timing timing2; do
  for w in $(seq 1 $NW); do $J experiments/runner.jl $t $w $NW & done; wait   # NW processos em paralelo
done
$J experiments/time_profile.jl $BCDMO_PROTOCOL
$J experiments/analysis/tables.jl $BCDMO_PROTOCOL
$J experiments/analysis/profiles.jl $BCDMO_PROTOCOL
$J experiments/analysis/section5.jl $BCDMO_PROTOCOL
$J experiments/analysis/supplement.jl $BCDMO_PROTOCOL
```

As matrizes reais são baixadas na primeira vez (rode `indicator.jl` sozinho antes, para que os processos não
baixem o mesmo arquivo ao mesmo tempo).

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
| `timing` e `timing2` (repetição da Seção 5.1)¹ | 2 260 | ≈ 37 000 s |
| `fronts`, `sensitivity`, `acceptance`, `family2`, `time_profile`, indicadores | ≈ 4 000 | ≈ 5 500 s |
| **Total** | | **≈ 137 000 s ≈ 38 h** |

¹ Tarefas acrescentadas na revisão; tempo na máquina de validação.

As execuções mais caras são as de FS e da variante só bloco 0 reiniciada com ``n = 5000``, ``c = 1`` (cerca de
11 500 s cada) e as dos métodos por blocos de segunda ordem com a perda de Cauchy (cerca de 16 min cada).

## Testes

`julia --project=. -e 'using Pkg; Pkg.test()'` roda os testes de unidade e compara as contagens exatas de 22
execuções pequenas com `test/count_reference.jl` (regenerado por `test/generate_counts.jl` depois de uma mudança
deliberada do método).
