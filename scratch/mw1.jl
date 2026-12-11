const WT = "/Users/cvg147/Documents/github/NodivWorkshop-border-lines"
include(joinpath(WT, "border_lines.jl")); include(joinpath(WT, "joint_borders.jl"))
mwcons(T) = let div = divergent_nodes(res_g; by=:rms, threshold=T)
    sos_consensus(res_g, sos_clusters(sos_distances(res_g, div; minoverlap=3), div; simcut=0.6); minmembers=2, minsos=1.0, minagreement=0.75, minoverlap=3)
end
regions_g = (; cons1=mwcons(2), cons2=mwcons(1.5))
bopts = (; smooth=2, minpiece=10, maxdetour=1.15, maxland=2000)
MW = Dict{Float64,Any}()
haslines(l) = l !== nothing && !isempty(l)
for mw in (Inf, 4000.0, 3000.0, 2000.0)
    b2 = border_lines(regions_g.cons1, birds_g; bopts..., maxwater=mw)
    b15 = border_lines(regions_g.cons2, birds_g; bopts..., maxwater=mw)
    n15, best = new_splits(b15, b2)
    len(ls) = haslines(ls) ? sum(_line_length, ls) : 0.0
    sp = [[(; cons=regions_g.cons1, k, name="2·$k") for k in eachindex(b2) if haslines(b2[k])];
          [(; cons=regions_g.cons2, k, name="1.5·$k") for k in eachindex(b15) if n15[k]]]
    MW[mw] = (; b2, b15, n15, splits=sp)
    @printf("maxwater %s: rms>2 with lines %d/%d, new rms>1.5 %d, splits %d, drawn %.0f km (grid units)\n",
        mw, count(haslines, b2), length(b2), count(n15), length(sp), sum(len, b2) + sum(len.(b15[n15]); init=0.0))
    println("   rms>2 without lines: ", [k for k in eachindex(b2) if !haslines(b2[k])],
        "; rms>1.5 dropped vs Inf: ", mw == Inf ? "-" : setdiff([s.name for s in MW[Inf].splits], [s.name for s in sp]),
        "; added: ", mw == Inf ? "-" : setdiff([s.name for s in sp], [s.name for s in MW[Inf].splits]))
    fig = border_overlay([(; name="2", cons=regions_g.cons1, lines=b2, keep=nothing, linewidth=3.5),
        (; name="1.5", cons=regions_g.cons2, lines=b15, keep=n15, linewidth=1.5)], birds_g;
        title="Borders of the consensus SOS splits, sea gaps up to $(mw) km")
    save(joinpath(SCR, "figs", "maxwater_overlay_$(Int(min(mw, 99999))).png"), fig)
end
