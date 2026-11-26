# Local server for the built documentation (docs/build), with automatic reload after each build:
#
#   julia +1.13.1 --project=docs docs/serve.jl          # http://localhost:8000/
#
# A script avoids quoting problems of the shell (Windows PowerShell drops the inner double quotes of -e '...').

using LiveServer
serve(dir=joinpath(@__DIR__, "build"))
