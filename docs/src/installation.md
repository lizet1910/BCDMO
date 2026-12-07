# Installation

We recommend the latest stable version of Julia, installed with [juliaup](https://julialang.org/downloads/).
Since version 1.0, code written for a version 1.x keeps working in the later versions 1.y
([Julia 1.0 announcement](https://julialang.org/blog/2018/08/one-point-zero/)). The experiments in this
documentation were run with Julia 1.13.1. The `experiments/` and `docs/` environments require Julia 1.11 or newer.

There are three environments:

| Environment | Folder | Use |
| :--- | :--- | :--- |
| package | `.` (`Project.toml`, `Manifest.toml`) | the method and the test problems; dependencies JuMP, HiGHS, Clarabel, MatrixMarket and standard libraries |
| experiments | `experiments/` | the pipeline; adds Plots and uses the package by path (`[sources] BCDMO = {path = ".."}`) |
| documentation | `docs/` | Documenter, DocumenterCitations and LiveServer |

To get the code and install the package and experiment environments:

```bash
git clone https://github.com/lizet1910/BCDMO.git
cd BCDMO
julia --project=. -e 'using Pkg; Pkg.instantiate(); Pkg.test()'
julia --project=experiments -e 'using Pkg; Pkg.instantiate()'
```

The `Manifest.toml` files pin the package versions used in the experiments. If, in a newer version of Julia, some
of these versions cannot be installed, `Pkg.update()` in the corresponding environment chooses compatible
versions; to reproduce the experiment environment exactly, use Julia 1.13.1 (`juliaup add 1.13.1` and
`julia +1.13.1`).

To build and browse this documentation locally:

```bash
julia --project=docs -e 'using Pkg; Pkg.instantiate()'
julia --project=docs docs/make.jl      # builds docs/build
julia --project=docs docs/serve.jl     # server at http://localhost:8000/, reloads on every build
```

## Real matrices

The nine matrices from the SuiteSparse collection [Davis2011University](@cite) used in the experiments
([Test problems](method/problems.md#Real-matrices)) are downloaded on first use to `data/` (an untracked folder)
and unpacked with `tar` (available on Linux, macOS and Windows 10 or newer). Internet access is needed once.

## Reproducibility

All random data and starting points use fixed seeds. Even so, the iteration counts of some runs may change from
one processor to another. Floating-point arithmetic is not associative, and numerical routines may perform the
operations in the order that is fastest for the processor. In Julia, `muladd` may be computed with a fused
multiply-add when the hardware provides this instruction, and the result may differ across machines
([`muladd` documentation](https://docs.julialang.org/en/v1/base/math/#Base.muladd)).
OpenBLAS, which Julia uses for dense linear algebra, chooses its routines according to the processor, and its
results may show small differences due to these fused instructions and to the order of operations
([OpenBLAS FAQ](https://github.com/OpenMathLib/OpenBLAS/wiki/Faq)). A difference in the last digit can reverse
the comparison in the acceptance test of Step 6, and from then on the runs follow different paths. In the
validation, the counts differ for the synthetic instances with ``n\ge1000``, in part of the runs of construction
(b), and with ``\epsilon = 10^{-3}``; the repository does not separate the effect of the machine from the effect
of an implementation difference ([Validation](results/validation.md)).
