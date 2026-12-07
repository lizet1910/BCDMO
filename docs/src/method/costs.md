# Medidas de custo

Toda execução devolve um [`BCDStats`](@ref). Os experimentos reportam três custos.

**Gradientes equivalentes** (`grad_evals`). Um gradiente parcial no bloco ``j`` conta ``n_j/n``; um gradiente
completo conta 1. No Algoritmo 1, isso inclui os testes do Passo 3 e o gradiente do Passo 7; em FS e FS-BB, um por
iteração mais o teste final. Com `reuse_gradients = true`, o gradiente do Passo 7 é montado com os gradientes
parciais do Passo 3 e não é contado de novo.

**Passadas pela matriz** (`matrix_passes`, Família 1). A fração dos elementos não nulos das matrizes ``A_i`` que foi
lida: um produto com as colunas de um bloco (gradiente parcial ou avaliação no ponto tentativo) soma
``\sum_i\mathrm{nnz}(A_i(:,J_j))/\sum_i\mathrm{nnz}(A_i)``; um recálculo completo do resíduo soma 1. Ao contrário
dos gradientes equivalentes, inclui as avaliações de ``F``. O contador é [`BCDMO.MATRIX_PASSES`](@ref); o executor
o zera antes de cada execução.

**Tempo** (`elapsed`), numa única thread, inclusive na álgebra linear densa: o executor fixa a OpenBLAS em 1 thread
(`BLAS.set_num_threads(1)`) e registra o número de threads na procedência de cada execução. O pipeline reporta o
mínimo das repetições quando indicado.

Outros contadores: iterações (`iter`, passos aceitos), passos no bloco 0 (`block0_steps`), avaliações de ``F``
(`fevals`), duplicações de ``\sigma`` (`doublings`; as do Passo 5 em `doublings_step5`, as demais são rejeições no
Passo 6), ``\sigma`` e ``G`` finais, maior resíduo da condição (7) (`max_residual`), blocos descartados pelas salvaguardas
(`numerical_discards`) e, com `measure_phases = true`, o número e o custo das iterações que chegam ao Passo 7
(`iter_step7`, `grad_evals_block0`, `matrix_passes_block0`, `fevals_block0`, `elapsed_block0`).

## Indicador L / L̄

[`block_lipschitz_ratio`](@ref)`(A, blocks)` é ``L/\bar L``, a razão entre ``\|A\|^2`` e a média de
``\|A(:,J_j)\|^2`` sobre os blocos, com ``\|A\|^2`` pelo método da potência e ``\|A(:,J_j)\|^2`` exato nos blocos
com até 1500 colunas (pelo método da potência nos maiores). Mede quanto as constantes dos blocos são menores que a
global; ``L/\bar L`` perto de 1 indica pouco a ganhar com blocos. Na construção (b), os experimentos usam a média
sobre ``A_1, A_2``; a versão local usa ``W(x)^{1/2}A_i``, com
``W(x) = \mathrm{diag}(|\varrho''((A_ix-b_i)_l)|)`` truncado em 1 (os pesos da Hessiana truncada), no ponto inicial e
no final (S2.5).
