# Instalação

Recomendamos a versão estável mais recente do Julia, instalada pelo [juliaup](https://julialang.org/downloads/).
Desde a versão 1.0, código escrito para uma versão 1.x continua funcionando nas versões 1.y seguintes
([anúncio do Julia 1.0](https://julialang.org/blog/2018/08/one-point-zero/)). Os experimentos desta documentação
foram rodados com o Julia 1.13.1. Os ambientes `experiments/` e `docs/` exigem o Julia 1.11 ou mais novo.

Há três ambientes:

| Ambiente | Pasta | Uso |
| :--- | :--- | :--- |
| pacote | `.` (`Project.toml`, `Manifest.toml`) | o método e os problemas-teste; dependências JuMP, HiGHS, Clarabel, MatrixMarket e bibliotecas padrão |
| experimentos | `experiments/` | o pipeline; acrescenta o Plots e usa o pacote pelo caminho (`[sources] BCDMO = {path = ".."}`) |
| documentação | `docs/` | Documenter, DocumenterCitations e LiveServer |

Para obter o código e instalar os ambientes do pacote e dos experimentos:

```bash
git clone https://github.com/lizet1910/BCDMO.git
cd BCDMO
julia --project=. -e 'using Pkg; Pkg.instantiate(); Pkg.test()'
julia --project=experiments -e 'using Pkg; Pkg.instantiate()'
```

Os arquivos `Manifest.toml` fixam as versões dos pacotes usadas nos experimentos. Se, numa versão mais nova do
Julia, alguma dessas versões não puder ser instalada, `Pkg.update()` no ambiente correspondente escolhe versões
compatíveis; para reproduzir exatamente o ambiente dos experimentos, use o Julia 1.13.1 (`juliaup add 1.13.1` e
`julia +1.13.1`).

Para gerar e consultar esta documentação localmente:

```bash
julia --project=docs -e 'using Pkg; Pkg.instantiate()'
julia --project=docs docs/make.jl      # gera docs/build
julia --project=docs docs/serve.jl     # servidor em http://localhost:8000/, recarrega a cada build
```

## Matrizes reais

As nove matrizes da coleção SuiteSparse [Davis2011University](@cite) usadas nos experimentos
([Problemas-teste](method/problems.md#Matrizes-reais)) são baixadas no primeiro uso para `data/` (pasta não
versionada) e descompactadas com `tar` (presente no Linux, no macOS e no Windows 10 ou mais novo). É preciso acesso à internet uma vez.

## Reprodutibilidade

Todos os dados aleatórios e pontos iniciais usam sementes fixas. Mesmo assim, as contagens de iterações de algumas
execuções podem mudar de um processador para outro. A aritmética de ponto flutuante não é associativa, e as
rotinas numéricas podem fazer as operações na ordem mais rápida para o processador. No Julia, `muladd` pode ser
calculado com uma multiplicação e soma fundidas quando o hardware oferece essa instrução, e o resultado pode ser
diferente em máquinas diferentes ([documentação de `muladd`](https://docs.julialang.org/en/v1/base/math/#Base.muladd)).
A OpenBLAS, usada pelo Julia na álgebra linear densa, escolhe as rotinas conforme o processador, e seus resultados
podem ter pequenas diferenças devidas a essas instruções fundidas e à ordem das operações
([FAQ da OpenBLAS](https://github.com/OpenMathLib/OpenBLAS/wiki/Faq)). Uma diferença no último dígito pode inverter
a comparação do teste de aceitação do Passo 6, e a partir daí as execuções seguem caminhos diferentes. Na
validação, as contagens diferem nas sintéticas com ``n\ge1000``, em parte das execuções da construção (b) e com
``\epsilon = 10^{-3}``; o repositório não separa o efeito da máquina do efeito de uma diferença de implementação
([Validação](results/validation.md)).
