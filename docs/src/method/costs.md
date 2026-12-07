# Cost measures

Every run returns a [`BCDStats`](@ref). The experiments report three costs.

**Equivalent gradients** (`grad_evals`). A partial gradient in block ``j`` counts ``n_j/n``; a full gradient
counts 1. In Algorithm 1, this includes the tests of Step 3 and the gradient of Step 7; in FS and FS-BB, one per
iteration plus the final test. With `reuse_gradients = true`, the gradient of Step 7 is assembled from the partial
gradients of Step 3 and is not counted again.

**Matrix passes** (`matrix_passes`, Family 1). The fraction of the nonzero entries of the matrices ``A_i`` that was
read: a product with the columns of a block (partial gradient or evaluation at the trial point) adds
``\sum_i\mathrm{nnz}(A_i(:,J_j))/\sum_i\mathrm{nnz}(A_i)``; a full recomputation of the residual adds 1. Unlike
equivalent gradients, it includes the evaluations of ``F``. The counter is [`BCDMO.MATRIX_PASSES`](@ref); the
runner resets it before each run.

**Time** (`elapsed`), on a single thread, including dense linear algebra: the runner fixes OpenBLAS at 1 thread
(`BLAS.set_num_threads(1)`) and records the number of threads in the provenance of each run. The pipeline reports
the minimum over the repetitions when indicated.

Other counters: iterations (`iter`, accepted steps), steps in block 0 (`block0_steps`), evaluations of ``F``
(`fevals`), doublings of ``\sigma`` (`doublings`; those of Step 5 in `doublings_step5`, the others are rejections
in Step 6), final ``\sigma`` and ``G``, largest residual of condition (7) (`max_residual`), blocks discarded by the
safeguards (`numerical_discards`) and, with `measure_phases = true`, the number and cost of the iterations that
reach Step 7 (`iter_step7`, `grad_evals_block0`, `matrix_passes_block0`, `fevals_block0`, `elapsed_block0`).

## Indicator L / L̄

[`block_lipschitz_ratio`](@ref)`(A, blocks)` is ``L/\bar L``, the ratio between ``\|A\|^2`` and the mean of
``\|A(:,J_j)\|^2`` over the blocks, with ``\|A\|^2`` computed by the power method and ``\|A(:,J_j)\|^2`` exactly for
blocks with up to 1500 columns (by the power method for the larger ones). It measures how much smaller the block
constants are than the global one; ``L/\bar L`` close to 1 indicates little to gain from blocks. In construction
(b), the experiments use the mean over ``A_1, A_2``; the local version uses ``W(x)^{1/2}A_i``, with
``W(x) = \mathrm{diag}(|\varrho''((A_ix-b_i)_l)|)`` truncated at 1 (the weights of the truncated Hessian), at the
starting point and at the final point (S2.5).
