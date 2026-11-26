# Tabelas e figuras

As análises gravam em `experiments/tables/`, para um protocolo, com rótulos em inglês:

| Arquivo | Conteúdo |
| :--- | :--- |
| `tab_regras`, `tab_escalas`, `tab_concorrentes`, `tab_concorrentes-tempo`, `tab_grad`, `tab_tempo`, `tab_naoconvexo`, `tab_naoconvexo-tempo` | corpos das Tab. 1–8 |
| `dispersao_indicador_global` | Fig. 1 |
| `tab_S1` … `tab_S10`, `tab_S2_metrics` | corpos das tabelas do suplementar |
| `fig_S1_grad`, `fig_S1_time`, `fig_S2_r2`, `fig_S2_r3`, `fig_S3_ff1` | figuras do suplementar |
| `supplement_<protocolo>.txt` | números citados no texto (S1.1–S3.1 e a seção não convexa) |

e, em `experiments/results/<tarefa>/summary_<protocolo>.csv`, as medianas e os quartis de cada grupo de execuções.

!!! note "Situação"
    Os experimentos revisados (protocolo `:current`) ainda não foram rodados. As execuções de validação com o
    protocolo `:published` estão em `experiments/results/`; as tabelas completas da versão revisada entram nesta
    página quando forem rodadas.
