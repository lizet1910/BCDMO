# Documentação local

As páginas estão em `docs/src/` (em português até a versão final do artigo; as docstrings e o código estão em
inglês). Documenter.jl, DocumenterCitations.jl e LiveServer.jl rodam num ambiente Julia separado
(`docs/Project.toml`), com o BCDMO tomado do repositório pelo caminho. Recomendamos a versão estável mais
recente do Julia; este ambiente exige o Julia 1.11 ou mais novo, e os experimentos foram rodados com o Julia 1.13.1.

Uma vez, na raiz do repositório:

```sh
julia --project=docs -e 'using Pkg; Pkg.instantiate()'
```

Gerar a documentação:

```sh
julia --project=docs docs/make.jl
```

Iniciar o servidor local (em outro terminal; fica rodando):

```sh
julia --project=docs docs/serve.jl
```

Abra <http://localhost:8000/>. A cada novo build, a página aberta se recarrega sozinha; se o navegador recarregar
no meio do build e mostrar "Directory listing", aperte F5 quando o build terminar. Pare o servidor com `Ctrl+C`.
