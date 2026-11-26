# Referência da API

As docstrings estão em inglês, como o código.

```@docs
BCDMO
```

## Algoritmo 1 e métodos comparados

```@docs
bcdmo
BCDOptions
BCDStats
steepest_descent
```

## Medidas e subproblema

```@docs
stationarity_measure
solve_subproblem
BCDMO.qp_simplex
```

## Problemas

```@docs
AbstractMOProblem
nobjectives
nvariables
objectives
objectives_step
BCDMO.objectives_delta
block_jacobian
curvature_matrices
curvature_bound
curvature_psd
LpRegression
lp_regression_same_matrix
lp_regression_split_rows
LinearPower
linear_power_blocks
JOS1
Scalarized
synthetic_matrix
read_matrix
scale_blocks
consecutive_blocks
BCDMO.MATRIX_PASSES
```

## Frentes e métricas

```@docs
multistart
nondominated
summarize
save_stats
front_metrics
hypervolume
spread
performance_profile
block_lipschitz_ratio
```
