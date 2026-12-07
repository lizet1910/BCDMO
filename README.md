# BCDMO

[![Documentation](https://img.shields.io/badge/docs-online-blue.svg)](https://lizet1910.github.io/BCDMO/)
[![arXiv](https://img.shields.io/badge/arXiv-2611.33441-b31b1b.svg)](https://doi.org/10.48550/arXiv.2611.33441)

Julia code of the article *A block coordinate descent method for nonconvex multiobjective optimization under Hölder
continuity* ([arXiv:2611.33441](https://doi.org/10.48550/arXiv.2611.33441)).

The package implements Algorithm 1 of the article (block coordinate descent with quadratic regularization, one
regularization parameter per block and a joint step in all the variables), the methods it is compared with
(multiobjective steepest descent of Fliege and Svaiter, monotone and with Barzilai–Borwein step and nonmonotone line
search) and the test problems. The `experiments/` folder holds a pipeline that runs every experiment of the article
and of its supplementary material and generates the tables and figures.

**Documentation: <https://lizet1910.github.io/BCDMO/>** — method, installation, quick start, each experiment, cost,
validation and API.

## Installation

Julia 1.11 or newer (the experiments were run with Julia 1.13.1; package versions are pinned in the `Manifest.toml`
files):

```bash
git clone https://github.com/lizet1910/BCDMO.git
cd BCDMO
julia --project=. -e 'using Pkg; Pkg.instantiate(); Pkg.test()'      # package and tests
julia --project=experiments -e 'using Pkg; Pkg.instantiate()'        # experiments
```

## Reproducing the results

```bash
experiments/run_all.sh 1    # first session: indicators, matrix statistics, time profile and all tasks
experiments/run_all.sh 2    # second session: repetition of the timed runs (Section 5.1)
experiments/run_all.sh 3    # validation against the original code (protocol original)
```

`run_all.sh` is for Linux; the [Running](https://lizet1910.github.io/BCDMO/experiments/running.html) page gives the
analyses that write the tables and figures, how to run a single task on any system, and the cost (about 29 h of CPU
time; 4 h 40 min with eight processes).

## Citation

If you use this code, please cite the article (GitHub's "Cite this repository" button reads `CITATION.cff`):

```bibtex
@misc{SantaCruzCalderon2026BCD,
  author        = {Santa Cruz Calder{\'o}n, Lizet and Matos Ascona, John Frank and Amaral, Vitaliano de Sousa and
                   Souza, Danilo Rodrigues},
  title         = {A block coordinate descent method for nonconvex multiobjective optimization under {H}{\"o}lder
                   continuity},
  year          = {2026},
  eprint        = {2611.33441},
  archivePrefix = {arXiv},
  primaryClass  = {math.OC},
  doi           = {10.48550/arXiv.2611.33441}
}
```

## License

MIT (see `LICENSE`).
