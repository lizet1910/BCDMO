# Versões em inglês das figuras do artigo e do material suplementar, redesenhadas a partir
# dos CSV de `resultados` (não roda nenhum experimento; leva poucos segundos).
# Grava em `figuras_en`, com os mesmos nomes de arquivo usados no .tex:
#   Figura 1:  dispersao_indicador_global.pdf (mesmo gráfico do script 27);
#   Figura S1: perfil_tabela4_grad.pdf e perfil_tabela4_tempo.pdf (script 24);
#   Figura S2: frente_r2.pdf e frente_r3.pdf (script 24);
#   Figura S3: frentes_F6_FF1.pdf (script 24).
# As figuras são gravadas já no tamanho de impressão (em pontos), para serem incluídas no .tex
# sem mudança de escala: assim as letras saem com 8 a 10 pt, como pede a revista.

using DelimitedFiles, Plots
gr()

const PASTA_EN = joinpath(@__DIR__, "..", "figuras_en")
mkpath(PASTA_EN)

# ---------------- Figuras S1 a S3: script 24 com idioma = :en ----------------
src24 = read(joinpath(@__DIR__, "24_figuras_finais.jl"), String)
trocas = [
    "idioma = :pt" => "idioma = :en",
    "pasta_fig = joinpath(@__DIR__, \"..\", \"figuras\")" => "pasta_fig = joinpath(@__DIR__, \"..\", \"figuras_en\")",
    # tamanho de impressão e letras de 8 a 10 pt
    "guidefontsize=12, tickfontsize=10, legendfontsize=9" => "guidefontsize=10, tickfontsize=8, legendfontsize=8",
    "size=(500, 400)" => "size=(330, 240)",
    # as duas frentes ficam lado a lado no suplemento, cada uma com metade da largura
    "pasta_res = joinpath(@__DIR__, \"..\", \"resultados\")" =>
        "estilo_meia = merge(estilo, (size=(215, 180),))\nestilo_perfil = merge(estilo, (size=(440, 230),))\npasta_res = joinpath(@__DIR__, \"..\", \"resultados\")",
    # nos perfis de desempenho, a legenda fica à direita do gráfico, sem cobrir as curvas
    "legend=:bottomright,\n               xlims=(0, xmax), ylims=(0, 1.02), estilo...)" =>
        "legend=:outerright,\n               xlims=(0, xmax), ylims=(0, 1.02), estilo_perfil...)",
    "estilo...)\nsavefig(p, joinpath(pasta_fig, \"frente_r2.pdf\"))" => "estilo_meia...)\nsavefig(p, joinpath(pasta_fig, \"frente_r2.pdf\"))",
    "estilo...)\nsavefig(p, joinpath(pasta_fig, \"frente_r3.pdf\"))" => "estilo_meia...)\nsavefig(p, joinpath(pasta_fig, \"frente_r3.pdf\"))",
    "ms=4, markerstrokewidth=0.3" => "ms=3, markerstrokewidth=0.3",
]
for (alvo, _) in trocas
    occursin(alvo, src24) || error("trecho não encontrado no script 24: $alvo")
end
src24 = replace(src24, trocas...)
include_string(Main, src24, joinpath(@__DIR__, "24_figuras_finais.jl"))

# ---------------- Figura 1: mesmo gráfico do script 27, com rótulos em inglês ----------------
pasta_r = joinpath(@__DIR__, "..", "resultados")

function ler(arq)
    d, c = readdlm(joinpath(pasta_r, arq), ','; header=true)
    nomes = strip.(string.(vec(c)))
    return d, k -> findfirst(==(k), nomes)
end
"Razões gradientes(blocos)/gradientes(só bloco 0) por instância, a partir de um CSV de medianas."
function razoes(arq, rot_blocos, rot_b0; chave=(d, col, l) -> string(d[l, col("instancia")]))
    d, col = ler(arq)
    g = Dict{String,Dict{String,Float64}}()
    for l in 1:size(d, 1)
        v = string(d[l, col("variante")]); x = d[l, col("grad_equiv")]
        x isa Number || continue
        get!(g, chave(d, col, l), Dict{String,Float64}())[v] = Float64(x)
    end
    return Dict(k => v[rot_blocos] / v[rot_b0] for (k, v) in g if haskey(v, rot_blocos) && haskey(v, rot_b0))
end

# indicador L/L̄ das matrizes reais e da sintética (gravado pelo script 27)
dL, _ = ler("indicador_local.csv")
ind = Dict(strip(string(dL[l, 1])) => Any[dL[l, k] for k in 1:size(dL, 2)] for l in 1:size(dL, 1))

# sintéticas convexas (Tabela 2): indicador do script 18a
dI, cI = ler("indicador_blocos.csv")
ind_sint = Dict((Int(dI[l, cI("n")]), Float64(dI[l, cI("c")])) => Float64(dI[l, cI("L_sobre_media_Lj")])
                for l in 1:size(dI, 1) if string(dI[l, cI("matriz")]) == "sintetica")

R50, R1000 = "random, n = 50", "random, n ≥ 1000"
RA, RB, CB = "real, construction (a)", "real, construction (b)", "Cauchy, construction (b)"
pts = Dict{String,Vector{Tuple{Float64,Float64}}}()
for arq in ("escalas_heterogeneas.csv", "matrizes_grandes.csv")
    d, col = ler(arq)
    g = Dict{Tuple{Int,Float64},Dict{String,Float64}}()
    for l in 1:size(d, 1)
        nn = parse(Int, split(string(d[l, col("cenario")]), "= ")[2]); c = Float64(d[l, col("c")])
        get!(g, (nn, c), Dict{String,Float64}())[string(d[l, col("variante")])] = Float64(d[l, col("grad_equiv")])
    end
    for ((nn, c), v) in g
        fam = nn == 50 ? R50 : R1000
        push!(get!(pts, fam, Tuple{Float64,Float64}[]), (ind_sint[(nn, c)], v["blocos, σ por bloco"] / v["só bloco 0"]))
    end
end
ra = razoes("tabela4_reais.csv", "blocos, 1ª ordem", "só bloco 0")
rb = razoes("construcao_b_reais.csv", "blocos, 1ª ordem", "só bloco 0")
rc = razoes("nao_convexo_reais.csv", "blocos, 1ª ordem", "só bloco 0")
rs = razoes("nao_convexo_sinteticas.csv", "blocos, 1ª ordem", "só bloco 0")
pts[RA] = [(Float64(ind[k][2]), v) for (k, v) in ra]
pts[RB] = [(Float64(ind[k][3]), v) for (k, v) in rb]
pts[CB] = [(Float64(ind[k][3]), v) for (k, v) in rc]
haskey(rs, "sintetica") && push!(pts[CB], (Float64(ind["sintetica"][3]), rs["sintetica"]))

estilos = [(R50, "#999999", :circle), (R1000, "#0072B2", :circle),
           (RA, "#009E73", :diamond), (RB, "#E69F00", :utriangle), (CB, "#D55E00", :xcross)]
fig = plot(; xlabel="\$L/\\bar L\$ (matrix A)", ylabel="blocks / block 0 only", yscale=:log10,
           legend=:topright, framestyle=:box, grid=false, size=(340, 255), guidefontsize=10,
           tickfontsize=8, legendfontsize=8)
hline!(fig, [1.0]; color=:gray60, lw=1, label="")
for (fam, cor, m) in estilos
    haskey(pts, fam) || continue
    v = pts[fam]
    scatter!(fig, first.(v), last.(v); label=fam, color=cor, marker=m, ms=4, markerstrokewidth=0.5)
end
savefig(fig, joinpath(PASTA_EN, "dispersao_indicador_global.pdf"))

println("Figuras em inglês gravadas em ", abspath(PASTA_EN))
