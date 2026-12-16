# Runs the new script.jl section verbatim from the worktree, on data from the main checkout
using Shapefile: Shapefile; using CairoMakie, DataFrames, JLD2, Nodiv, NodivMakie, Phylo, SpatialEcology, Statistics
const WT = "/Users/cvg147/Documents/github/NodivWorkshop-border-lines"
include(joinpath(WT, "regions.jl")); include(joinpath(WT, "border_lines.jl")); include(joinpath(WT, "joint_borders.jl"))
cd("/Users/cvg147/Documents/github/NodivWorkshop")
birds_g = load("data/objects.jld2", "birds_g"); res_g = load("data/node_analysis.jld2", "res_g")
cons(T) = let div = divergent_nodes(res_g; by=:rms, threshold=T)
    sos_consensus(res_g, sos_clusters(sos_distances(res_g, div; minoverlap=3), div; simcut=0.6); minmembers=2, minsos=1.0, minagreement=0.75, minoverlap=3)
end
regions_g = (; cons1=cons(2), cons2=cons(1.5))
src = read(joinpath(WT, "script.jl"), String)
a = findfirst("const BORDER_SMOOTH", src).start
b = findfirst("### ---- The node explorers", src).start - 1
sec = replace(src[a:b], "save(\"figures/" => "save(\"$(@__DIR__)/figs/branch_")
@time include_string(Main, sec)
sp, fi, S = border_support(joint_g, joint_lines_g)
println(length(joint_splits_g), " splits; ", border_support_stats(sp, fi, S))
