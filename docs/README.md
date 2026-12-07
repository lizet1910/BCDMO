# Local documentation

The pages are in `docs/src/`. Documenter.jl, DocumenterCitations.jl and LiveServer.jl run in a separate Julia
environment (`docs/Project.toml`), which takes BCDMO from the repository by its path. We recommend the latest stable
version of Julia; this environment requires Julia 1.11 or newer, and the experiments were run with Julia 1.13.1.

Once, at the root of the repository:

```sh
julia --project=docs -e 'using Pkg; Pkg.instantiate()'
```

Build the documentation:

```sh
julia --project=docs docs/make.jl
```

Start the local server (in another terminal; it keeps running):

```sh
julia --project=docs docs/serve.jl
```

Open <http://localhost:8000/>. After each new build, the open page reloads by itself; if the browser reloads in the
middle of the build and shows "Directory listing", press F5 when the build finishes. Stop the server with `Ctrl+C`.

The online version, built from the `main` branch by `.github/workflows/docs.yml`, is at
<https://lizet1910.github.io/BCDMO/>.
