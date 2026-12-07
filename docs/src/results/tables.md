# Tables and figures

The analyses write to `experiments/tables/`, with labels in English, one file `<name>_<protocol>` per output:
`.tex` for the table bodies (`tab_*`), `.pdf` for the figures and `.txt` for the reports.

| File | Content | Script |
| :--- | :--- | :--- |
| `tab_rules`, `tab_synthetic`, `pp_convex_grad`, `pp_convex_time`, `tab_cauchy` | Tab. 1, Tab. 2, Fig. 1 and Tab. 3 of Section 5 (correspondence below) | `tables.jl`, `profiles.jl` |
| `section5` | provenance and status of the runs and numbers cited in the text of Section 5 that are not in the tables | `section5.jl` |
| `profiles` | fractions of the performance profiles and instances of the problems of each fraction | `profiles.jl` |
| `tab_scales`, `tab_competitors`, `tab_competitors-time`, `tab_grad`, `tab_time`, `tab_nonconvex`, `tab_nonconvex-time`, `scatter_indicator_global`, `pp_cauchy_grad`, `pp_cauchy_time` | tables and figures outside the main text (see [Experiments of the main text](../experiments/main_text.md)) | `tables.jl`, `profiles.jl` |
| `tab_S1`, `tab_S2_metrics`, `tab_S3` … `tab_S10` | table bodies of the supplement | `supplement.jl` |
| `fig_S1_grad`, `fig_S1_time`, `fig_S2_r2`, `fig_S2_r3`, `fig_S3_ff1` | figures of the supplement | `supplement.jl` |
| `supplement` | numbers cited in the supplement and, with the Cauchy-type loss, in Section 5.5 | `supplement.jl` |

Correspondence with the manuscript (the file names do not follow the labels of the `.tex`):

| Manuscript | File |
| :--- | :--- |
| Tab. 1 (`tab:regras`) | `tab_rules` |
| Tab. 2 (`tab:concorrentes`) | `tab_synthetic` |
| Fig. 1 (`pp_convexo_grad.pdf`, `pp_convexo_tempo.pdf` in the `.tex`) | `pp_convex_grad`, `pp_convex_time` |
| Tab. 3 (`tab:naoconvexo`) | `tab_cauchy` |

`tab_competitors` and `tab_nonconvex` are not Tab. 2 and 3: they are tables outside the text.

Each analysis also writes, through `summaries.jl`, `experiments/results/<task>/summary_<protocol>.csv`: for
each group of runs, the number of runs and of runs that converged, the medians and quartiles of the measures and the
largest residual. There is one summary for each task, except `validation`, `timing`, `columns` and `intro`.

The results of Section 5 come from the runs with the `:current` protocol of the run at commit `7d7a649` (machine and
configuration in [Running](../experiments/running.md)). The task `timing` repeats the timed runs in another
session, for the time criterion of Section 5.1. The runs with the `:original` protocol are those of the
[validation](validation.md).
