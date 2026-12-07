# Tabelas e figuras

As análises gravam em `experiments/tables/`, com rótulos em inglês, um arquivo `<nome>_<protocolo>` por saída:
`.tex` para os corpos das tabelas (`tab_*`), `.pdf` para as figuras e `.txt` para os relatórios.

| Arquivo | Conteúdo | Script |
| :--- | :--- | :--- |
| `tab_regras`, `tab_sinteticas`, `pp_convex_grad`, `pp_convex_time`, `tab_cauchy` | Tab. 1, Tab. 2, Fig. 1 e Tab. 3 da Seção 5 (correspondência abaixo) | `tables.jl`, `profiles.jl` |
| `section5` | procedência e status das execuções e números citados no texto da Seção 5 que não estão nas tabelas | `section5.jl` |
| `profiles` | frações dos perfis de desempenho e instâncias dos problemas de cada fração | `profiles.jl` |
| `tab_escalas`, `tab_concorrentes`, `tab_concorrentes-tempo`, `tab_grad`, `tab_tempo`, `tab_naoconvexo`, `tab_naoconvexo-tempo`, `dispersao_indicador_global`, `pp_cauchy_grad`, `pp_cauchy_time` | tabelas e figuras fora do texto principal (ver [Experimentos do texto principal](../experiments/main_text.md)) | `tables.jl`, `profiles.jl` |
| `tab_S1`, `tab_S2_metrics`, `tab_S3` … `tab_S10` | corpos das tabelas do suplementar | `supplement.jl` |
| `fig_S1_grad`, `fig_S1_time`, `fig_S2_r2`, `fig_S2_r3`, `fig_S3_ff1` | figuras do suplementar | `supplement.jl` |
| `supplement` | números citados no suplementar e, com a perda do tipo Cauchy, na Seção 5.5 | `supplement.jl` |

Correspondência com o manuscrito (os nomes dos arquivos não seguem os rótulos do `.tex`):

| Manuscrito | Arquivo |
| :--- | :--- |
| Tab. 1 (`tab:regras`) | `tab_regras` |
| Tab. 2 (`tab:concorrentes`) | `tab_sinteticas` |
| Fig. 1 (`pp_convexo_grad.pdf`, `pp_convexo_tempo.pdf` no `.tex`) | `pp_convex_grad`, `pp_convex_time` |
| Tab. 3 (`tab:naoconvexo`) | `tab_cauchy` |

`tab_concorrentes` e `tab_naoconvexo` não são as Tab. 2 e 3: são tabelas fora do texto.

Cada análise também grava, por meio de `summaries.jl`, `experiments/results/<tarefa>/summary_<protocolo>.csv`: para
cada grupo de execuções, o número de execuções e de execuções que convergiram, as medianas e os quartis das medidas e o
maior resíduo. Há um resumo para cada tarefa, salvo `validation`, `timing`, `columns` e `intro`.

Os resultados da Seção 5 vêm das execuções com o protocolo `:current` da rodada do commit `7d7a649` (máquina e
configuração em [Execução](../experiments/running.md)). A tarefa `timing` repete as execuções cronometradas em outra
sessão, para o critério de tempo da Seção 5.1. As execuções com o protocolo `:original` são as da
[validação](validation.md).
