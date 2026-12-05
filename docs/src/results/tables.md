# Tabelas e figuras

As análises gravam em `experiments/tables/`, para um protocolo (sufixo `_<protocolo>`), com rótulos em inglês:

| Arquivo | Conteúdo | Script |
| :--- | :--- | :--- |
| `tab_regras`, `tab_sinteticas`, `tab_cauchy` | corpos das Tab. 1–3 da Seção 5 | `tables.jl` |
| `pp_convex_grad`, `pp_convex_time` | Fig. 1 da Seção 5 | `profiles.jl` |
| `section5_<protocolo>.txt` | procedência e status das execuções e números citados no texto da Seção 5 que não estão nas tabelas | `section5.jl` |
| `profiles_<protocolo>.txt` | frações dos perfis de desempenho e instâncias dos problemas de cada fração | `profiles.jl` |
| `tab_escalas`, `tab_concorrentes`, `tab_concorrentes-tempo`, `tab_grad`, `tab_tempo`, `tab_naoconvexo`, `tab_naoconvexo-tempo`, `dispersao_indicador_global`, `pp_cauchy_grad`, `pp_cauchy_time` | tabelas e figuras fora do texto principal (ver [Experimentos do texto principal](../experiments/main_text.md)) | `tables.jl`, `profiles.jl` |
| `tab_S1` … `tab_S10`, `tab_S2_metrics` | corpos das tabelas do suplementar | `supplement.jl` |
| `fig_S1_grad`, `fig_S1_time`, `fig_S2_r2`, `fig_S2_r3`, `fig_S3_ff1` | figuras do suplementar | `supplement.jl` |
| `supplement_<protocolo>.txt` | números citados no suplementar e, com a perda de Cauchy, na Seção 5.5 | `supplement.jl` |

e, em `experiments/results/<tarefa>/summary_<protocolo>.csv`, as medianas e os quartis de cada grupo de execuções.

Os resultados da Seção 5 vêm das execuções com o protocolo `:current` em `experiments/results/` (arquivos
`w<w>_current.csv`), feitas por `experiments/run_all.sh` num Intel i9-12900K com oito processos, cada um preso a um
núcleo de desempenho e com a álgebra linear em uma thread; cada linha grava o commit, a máquina e a data. A tarefa
`timing` repete as execuções cronometradas em outra sessão, para o critério de tempo da Seção 5.1. As execuções com o protocolo `:original` são as da [validação](validation.md).
