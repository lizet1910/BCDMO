# Validação contra a versão original

A versão original dos experimentos é o código dos autores no commit `f57f7eb`, com os resultados em `resultados/`.
O pipeline foi rodado de novo com o protocolo `:original` (mesma contagem de gradientes e mesma memória de FS-BB do
código original) e comparado com esses CSV: execução a execução quando o original guardou cada execução, pelas
medianas e métricas quando guardou só o resumo. A comparação é de contagens (iterações, avaliações de ``F``,
gradientes equivalentes), de valores de ``F`` e de métricas; tempos não são comparados.

**Rodada.** `experiments/run_all.sh 3` (ver [Execução](../experiments/running.md)): commit `5c32eba`, Intel
i9-12900K, Julia 1.13.1, oito processos presos aos núcleos de desempenho, álgebra linear em uma thread; 5 180
execuções e os 30 laços cronometrados, todos com a mesma procedência, sem arquivos alterados. Arquivos:

| Arquivo | Conteúdo |
| :--- | :--- |
| `results/validation/w*_original.csv` | amostra do texto principal (578 execuções, `tasks/validation.jl`) |
| `results/{real_eps3,fronts,sensitivity,acceptance,family2,cauchy_budget}/w*_original.csv` | tarefas do material suplementar (4 602 execuções) |
| `results/time_profile/time_profile_original.csv` | laços cronometrados da S1.4 |
| `results/validation/val_report.txt` | relatório do texto principal (`analysis/validation.jl`) |
| `results/validation/sup_report.txt` | relatório do material suplementar (`analysis/validation_supplement.jl`) |

O indicador local da S2.5 não depende do protocolo e vem da rodada do manuscrito (`results/indicator/`).

## Texto principal (578 execuções)

Execuções com iterações, avaliações de ``F`` e gradientes iguais aos do CSV original:

| Grupo | Execuções | Idênticas |
| :--- | ---: | ---: |
| Tab. 1 (`rules`) | 320 | 320 |
| matrizes reais, construção (a) (`real`: os dois modelos, FS, FS-BB) | 106 | 106 |
| matrizes reais, construção (b), perda convexa | 36 | 33 |
| matrizes reais, construção (b), perda do tipo Cauchy | 27 | 11 |
| sintéticas com ``n = 50`` e ``n = 1000`` (`scales`; diferenças só com ``n = 1000``) | 64 | 60 |
| sintéticas com ``n = 1000`` (`competitors`) | 16 | 4 |
| sintéticas com ``n = 2000`` (`real`) | 9 | 3 |

## Material suplementar (4 602 execuções)

| Comparação | Resultado |
| :--- | :--- |
| Tab. S1 (``\epsilon = 10^{-3}``), 900 execuções | 733 idênticas: FS e a variante só bloco 0 em todas as 180; FS-BB em 154, blocos de primeira ordem em 82 e de segunda ordem em 137 |
| Fig. S2, 300 execuções | todas idênticas, com o mesmo ``F`` final |
| Tab. S2, F1–F3 e F6 (quatro métodos) | idênticas: execuções que convergiram, pontos não dominados, pureza, ``\Gamma``, ``\Delta``, hipervolume, total de gradientes e ``F`` em cada ponto |
| Tab. S2, F4 e F5 (Franz5, construção (b)) | mesmos números de execuções que convergiram e de pontos não dominados; total de gradientes a menos de 1,2%, ``F`` a menos de ``10^{-4}`` (relativo) e pureza a menos de 0,03; idênticas na soma ponderada e, em F4, na variante só bloco 0 |
| S1.2, as seis instâncias que não são sintéticas com ``n = 1000`` | medianas idênticas |
| S1.2, sintéticas com ``n = 1000`` | medianas a menos de 2,4% |
| S1.3 (12 grupos) e S1.5 (7 valores de ``\omega``) | medianas idênticas |
| S1.4, laços cronometrados | iterações iguais nas matrizes reais (27 de 27) e diferentes na sintética (3 de 3) |
| S2.5, indicador local (10 instâncias) | diferença relativa de no máximo ``4\cdot10^{-5}`` |
| perda do tipo Cauchy, 300 s por execução (12 execuções) | terminam por tempo, salvo uma (blocos de primeira ordem, ponto 2); as contagens dependem da velocidade da máquina e não são comparadas |

## Onde as contagens diferem

As diferenças aparecem nas sintéticas com ``n\ge1000``, em parte das execuções na construção (b) e com
``\epsilon = 10^{-3}``, e em nenhuma execução da Tab. 1, das frentes F1–F3 e F6 nem das matrizes reais na construção (a)
com ``\epsilon = 10^{-2}``. São casos em que uma execução longa passa por muitos testes de aceitação, e uma diferença de
arredondamento numa soma pode mudar o resultado de um teste e, a partir daí, toda a execução. O repositório não tem
uma rodada do código original na mesma máquina, de modo que não separa o efeito da máquina do efeito de uma
diferença de implementação.
