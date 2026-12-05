# Validação contra a versão original

A versão original dos experimentos é o código dos autores no commit `f57f7eb` e os resultados em `resultados/`.
O pipeline foi rodado com o protocolo `:original` (mesma contagem e mesma memória de FS-BB do código original,
`f57f7eb`) num Intel i9-12900K (Linux, Julia 1.13.1, um processo por núcleo) e comparado, execução a execução, com
os CSV da versão original (`resultados/*_execucoes.csv` e os demais arquivos de `resultados/`). Relatórios:
`experiments/results/validation/val_report.txt` (texto principal, gerado por `analysis/validation.jl`) e
`sup_report.txt` (material suplementar).

## Dependência do processador

Algumas contagens mudam com o processador: um arredondamento diferente numa soma muda uma comparação do teste de
aceitação, e as execuções divergem. Isso acontece nas sintéticas com ``n\ge1000``, na construção (b), com a perda de
Cauchy e com ``\epsilon = 10^{-3}``; as matrizes reais na construção (a) com ``\epsilon = 10^{-2}`` dão as mesmas
contagens em todas as máquinas testadas. Onde as contagens diferem, o código original rodado na máquina de
validação dá as mesmas contagens do pipeline, de modo que as diferenças vêm da máquina, não do código. Os tempos
dependem da máquina (entre 0,6 e 1,2 vez os da versão original).

## Texto principal (578 execuções, uma amostra de cada tabela)

| Comparação | Resultado |
| :--- | :--- |
| Tab. 1, todas as 320 execuções | idênticas (iterações, avaliações, gradientes); medianas iguais às da versão original |
| matrizes reais, construção (a), 106 execuções (os dois modelos, FS, FS-BB) | idênticas |
| código original rodado na mesma máquina, 80 execuções | idênticas |
| sintéticas com ``n\ge1000``, construção (b), Cauchy, regra (ii) com ``n = 1000`` | em parte diferentes, pelo motivo acima |

## Material suplementar (4 602 execuções, completo)

| Comparação | Resultado |
| :--- | :--- |
| Fig. S2, 300 execuções | idênticas, ``F`` final igual |
| Tab. S2, F1–F3 e F6 | idênticas (convergência, gradientes, pontos não dominados, pureza, ``\Gamma``, ``\Delta``, hipervolume) |
| Tab. S2, F4–F5 (construção (b), Franz5) | total de gradientes a menos de 1,2% |
| S1.2, as seis instâncias que não dependem do processador | medianas idênticas; ``n = 1000`` a menos de 2,5% |
| S1.3 (12 grupos), S1.5 (7 valores de ``\omega``), indicador local (10 instâncias) | idênticos |
| S1.4, iterações dos laços cronometrados nas matrizes reais | idênticas (27/27) |
| Tab. S1 (``\epsilon = 10^{-3}``), 900 execuções | 733 idênticas; as diferenças estão só nos métodos por blocos e em FS-BB. O código original rodado na máquina de validação dá as iterações do pipeline (mk10-b3 com blocos e Franz6 com FS-BB, pontos 1–4), e não as do CSV original |
| perda de Cauchy com orçamento de 300 s | termina por tempo; depende da máquina |

## Observações sobre o pipeline

- No modelo de segunda ordem `:hess`, o bloco 0 também usa a Hessiana comum densa quando ``n\le2000`` (ver
  [Problemas-teste](../method/problems.md)).
- As comparações dos valores finais de ``F`` com a perda de Cauchy e as medianas de rejeições no Passo 6 são
  calculadas por `analysis/supplement.jl` (ver [Texto principal](../experiments/main_text.md)).
- O indicador ``L/\bar L`` de todas as instâncias é calculado por `indicator.jl`.
