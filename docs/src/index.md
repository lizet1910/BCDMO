# BCDMO

Código em Julia do manuscrito

> Calderón, Ascona, Amaral e Souza, *A block coordinate descent method for nonconvex multiobjective
> optimization under Hölder continuity* (em revisão). Preprint no arXiv:
> [doi.org/10.48550/arXiv.2611.33441](https://doi.org/10.48550/arXiv.2611.33441).

O pacote implementa o Algoritmo 1 do manuscrito (descida por blocos coordenados com regularização quadrática, um
parâmetro de regularização por bloco e um passo conjunto em todas as variáveis, o "bloco 0"), os métodos com que
ele é comparado (a máxima descida de Fliege e Svaiter [Fliege2000Steepest](@cite), monótona e com passo de
Barzilai–Borwein e busca não monótona), os problemas-teste e um pipeline que roda todos os experimentos do
manuscrito e do material suplementar e gera as tabelas e as figuras.

## Motivação

Em otimização multiobjetivo, queremos minimizar vários objetivos ``f_1,\dots,f_r`` ao mesmo tempo. Em geral não
existe um ponto que minimize todos, e a solução procurada é um ponto **Pareto-ótimo**: um ponto em que nenhum
objetivo pode diminuir sem que outro aumente. Problemas assim aparecem, por exemplo, quando várias tarefas de
aprendizado compartilham os mesmos parâmetros [Sener2018MultiTask](@cite). Trocar os objetivos por uma soma
ponderada torna o problema escalar, mas os pesos precisam ser escolhidos antes e, sem convexidade, alguns pontos
Pareto-ótimos não podem ser obtidos assim [Das1997Closer](@cite). Os métodos de descida multiobjetivo, como a
máxima descida de Fliege e Svaiter [Fliege2000Steepest](@cite), tratam todos os objetivos juntos e não precisam de
pesos: a cada iteração, calculam uma direção que diminui todos os objetivos ao mesmo tempo.

Esses métodos atualizam todas as variáveis em toda iteração, de modo que o custo de uma iteração cresce com a
dimensão do problema. Em otimização escalar, a forma clássica de reduzir esse custo é atualizar um bloco de
variáveis por vez [Tseng2001Convergence, Beck2013Convergence, Wright2015Coordinate](@cite); em problemas
convexos, a complexidade desses métodos é comparável à dos métodos de gradiente completo, com iterações muito mais
baratas [Nesterov2012Efficiency](@cite). Essa literatura tem crescido também sem convexidade e com gradientes
apenas Hölder-contínuos, como na regressão em ``\ell_p`` com ``p\in(1,2)``
[Amaral2022Complexity, Amaral2026Flexible](@cite). Em otimização multiobjetivo, a decomposição em blocos foi pouco
estudada [Soriano2026Decision, Tran2026Stochastic](@cite), e não conhecíamos um método determinístico por blocos
para problemas não convexos que use direções de descida comuns a todos os objetivos, tenha cotas de complexidade
e pare somente em pontos aproximadamente Pareto-estacionários.

A extensão não é imediata. Com ``f_1(x)=x_1+\tfrac12\|x\|^2``, ``f_2(x)=x_2+\tfrac12\|x\|^2`` e os blocos
``\{x_1\}`` e ``\{x_2\}``, o ponto ``x=0`` é estacionário em cada bloco, mas não é Pareto-estacionário, e todo passo
que muda uma só coordenada aumenta algum objetivo. O manuscrito mostra que isso não é um caso isolado: nenhum
método que use só blocos próprios e não aumente nenhum objetivo chega, em geral, à estacionariedade de Pareto. O
Algoritmo 1 resolve isso com um passo em todas as variáveis, o bloco 0, dado apenas quando nenhum bloco próprio
consegue progredir; o critério de parada usa a medida calculada em todas as variáveis, de modo que o método só
para em pontos ``\epsilon``-Pareto-estacionários.

Os experimentos ilustram os resultados teóricos: verificam com que frequência e a que custo o passo no bloco 0 é
usado, o efeito da regra com um parâmetro por bloco, em que problemas a descida por blocos compensa em relação a
métodos que atualizam todas as variáveis e o comportamento do método com modelos de segunda ordem, possivelmente
indefinidos, em problemas não convexos.

## Conteúdo

- [Instalação](installation.md) e [Início rápido](quickstart.md).
- Método: [Algoritmo 1](method/algorithm.md), [medidas de estacionariedade e subproblema](method/subproblem.md),
  [métodos comparados](method/steepest_descent.md), [problemas-teste](method/problems.md),
  [medidas de custo](method/costs.md).
- Experimentos: [pipeline](experiments/pipeline.md) (instâncias, métodos, protocolos, executor, análises),
  [execução](experiments/running.md) (comandos e custo), [texto principal](experiments/main_text.md) e
  [material suplementar](experiments/supplementary.md) (uma seção por tabela ou figura).
- Resultados: [validação](results/validation.md) contra o código e os dados originais, e
  [tabelas e figuras](results/tables.md).
- [Referência da API](api.md) (as docstrings estão em inglês, como o código).

## Organização do repositório

| Caminho | Conteúdo |
| ---: | :--- |
| `src/` | O pacote: Algoritmo 1 (`bcd.jl`, `options.jl`), medidas (`measure.jl`), subproblema (`subproblem.jl`), máxima descida (`steepest_descent.jl`), vários pontos iniciais e frentes (`pareto.jl`), métricas (`metrics.jl`), problemas-teste (`problems/`). |
| `test/` | Testes de unidade e regressão de contagens exatas (`Pkg.test()`). |
| `experiments/` | Pipeline dos experimentos: ambiente próprio, instâncias, métodos, executor, arquivos de tarefas, análises, resultados das rodadas de validação. |
| `docs/` | Esta documentação. |
| `resultados/` | Arquivos CSV da versão original dos experimentos (mantidos até os experimentos revisados os substituírem). |
| `figuras/` | Figuras da versão original dos experimentos, com rótulos em português. |
| `figuras_en/` | As mesmas figuras, com rótulos em inglês. |
