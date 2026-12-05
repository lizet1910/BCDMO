# BCDMO

Código em Julia do artigo

> *A block coordinate descent method for nonconvex multiobjective optimization under Hölder continuity*
> (preprint: [arXiv:2611.33441](https://doi.org/10.48550/arXiv.2611.33441))

Implementa o Algoritmo 1 do artigo (descida por blocos coordenados com regularização quadrática, um parâmetro de
regularização por bloco e um passo conjunto em todas as variáveis), os métodos com que ele é comparado (máxima
descida de Fliege e Svaiter, [doi:10.1007/s001860000043](https://doi.org/10.1007/s001860000043), monótona e com passo de Barzilai–Borwein e busca não monótona), os problemas-teste e
um pipeline que roda todos os experimentos do artigo e do material suplementar e gera as tabelas e as figuras.

A documentação completa (método, cada experimento, validação, API) está em `docs/`:

```bash
julia --project=docs -e 'using Pkg; Pkg.instantiate()'
julia --project=docs docs/make.jl
julia --project=docs docs/serve.jl          # http://localhost:8000/
```

Ver `docs/README.md`.

## Requisitos

Recomendamos a versão estável mais recente do Julia; os experimentos foram rodados com o Julia 1.13.1, e as
versões exatas dos pacotes estão fixadas nos arquivos `Manifest.toml`. Acesso à internet na primeira vez em que as matrizes reais são usadas (são baixadas da SuiteSparse
Matrix Collection para `data/`).

```bash
julia --project=. -e 'using Pkg; Pkg.instantiate(); Pkg.test()'      # pacote e testes
julia --project=experiments -e 'using Pkg; Pkg.instantiate()'        # experimentos
```

## Organização

| Caminho | Conteúdo |
| --- | --- |
| `src/` | Algoritmo 1 (`bcd.jl`, `options.jl`), medidas de estacionariedade (`measure.jl`), subproblema do bloco (`subproblem.jl`), máxima descida (`steepest_descent.jl`), vários pontos iniciais e frentes (`pareto.jl`), métricas (`metrics.jl`), problemas-teste (`problems/`). |
| `test/` | Testes de unidade e regressão de contagens exatas. |
| `experiments/` | Instâncias, métodos e protocolos, executor, um arquivo de tarefas por experimento (`tasks/`), análises (`analysis/`), resultados (`results/`). |
| `docs/` | Documentação (Documenter.jl). |
| `resultados/`, `figuras/`, `figuras_en/` | Resultados e figuras da versão original dos experimentos (os scripts que os geraram estão no histórico do repositório, pasta `exemplos/`). |

## Reproduzir os resultados

```bash
export BCDMO_PROTOCOL=current          # ou original, para reproduzir o código original
julia --project=experiments experiments/indicator.jl
julia --project=experiments experiments/runner.jl rules 1 4    # processo 1 de 4; um arquivo de tarefas por experimento
julia --project=experiments experiments/analysis/tables.jl $BCDMO_PROTOCOL
julia --project=experiments experiments/analysis/profiles.jl $BCDMO_PROTOCOL
julia --project=experiments experiments/analysis/section5.jl $BCDMO_PROTOCOL
julia --project=experiments experiments/analysis/supplement.jl $BCDMO_PROTOCOL
```

Os arquivos de tarefas são `rules`, `scales`, `competitors`, `real`, `nonconvex`, `columns`, `intro` e `timing`
(texto principal; a última repete as execuções cronometradas numa segunda sessão) e
`real_eps3`, `sensitivity`, `acceptance`, `family2`, `fronts` e `cauchy_budget` (material suplementar), além de
`experiments/time_profile.jl`, `experiments/matrices.jl` e `experiments/indicator.jl local`. As duas sessões dos
resultados do manuscrito foram rodadas por `experiments/run_all.sh 1` e `experiments/run_all.sh 2`. A documentação (páginas *Experimentos* e
*Execução*) dá, para cada tabela e figura, a tarefa, as instâncias, as opções e o custo (cerca de 50 h de CPU no
total). Todos os dados e pontos iniciais usam sementes fixas; os tempos, e as contagens de iterações de algumas
instâncias, dependem da máquina.

## Licença

MIT (ver `LICENSE`).

## Citação

Se usar este código, cite o artigo (preprint em https://doi.org/10.48550/arXiv.2611.33441; referência a completar
após a publicação).
