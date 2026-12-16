# One row per cluster: consensus SOS | strict (>= 2 members, pieces >= 10 cells) | one member enough (pieces >= 50 cells)
# Lines: black = the split's own line, magenta dashed = its line in the merged (joint) solution
OM = RUN["m1_p50"]
ix_, iy_, _, _ = grid_index(coordinates(birds_g)); nx_ = maximum(ix_)
catc = [RGBf(0.75, 0.15, 0.15), RGBf(0.25, 0.4, 0.85), RGBf(0.96, 0.75, 0.72), RGBf(0.78, 0.83, 0.97), RGBf(0.86, 0.86, 0.86)]
function sidecats(cons, k, mp)
    sv = view(cons.split, :, k)
    A, B = split_sides(sv, ix_, iy_, nx_; minpiece=mp)
    sA, sB = Set(A), Set(B)
    [cons.coverage[i, k] == 0 ? NaN : i in sA ? 1.0 : i in sB ? 2.0 : sv[i] == 1 ? 3.0 : sv[i] == -1 ? 4.0 : 5.0 for i in eachindex(sv)]
end
function panel!(pos, cons, k, mp, own, merged, title)
    ax = Axis(pos; title, aspect=DataAspect(), titlesize=11); hidedecorations!(ax)
    sitemap!(ax, sidecats(cons, k, mp), birds_g; colormap=cgrad(catc, 5; categorical=true), colorrange=(0.5, 5.5), empty_color=:white)
    own === nothing || for l in own; lines!(ax, l; color=:black, linewidth=1.8); end
    merged === nothing || for l in merged; lines!(ax, l; color=:magenta, linewidth=1.8, linestyle=:dash); end
    border_limits!(ax, birds_g)
end
function note(own, merged, isnew)
    own === nothing && return "one side too small: no line"
    isempty(own) && return "no line kept"
    merged === nothing && return isnew === false ? "repeats an rms > 2 line: not merged" : "not in the merged set"
    return ""
end
rows = [(lvl, k) for (lvl, cs) in (("2", regions_g.cons1), ("1.5", regions_g.cons2)) for k in eachindex(cs.labels)]
perpage = 7
for (pg, chunk) in enumerate(Iterators.partition(rows, perpage))
    fig = Figure(size=(2250, 340 * length(chunk) + 90))
    for (r, (lvl, k)) in enumerate(chunk)
        nm = "$lvl·$k"
        cS, cM = lvl == "2" ? (regions_g.cons1, M1.cons1) : (regions_g.cons2, M1.cons2)
        v = [cS.coverage[i, k] == 0 ? NaN : cS.consensus[i, k] for i in axes(cS.consensus, 1)]
        lim = quantile(abs.(filter(!isnan, v)), 0.98)
        ax = Axis(fig[r, 1]; title="$nm: " * join(replace.(cS.members[k], "Node " => ""), ", "), aspect=DataAspect(), titlesize=11); hidedecorations!(ax)
        sitemap!(ax, v, birds_g; colormap=Reverse(:RdBu_9), colorrange=(-lim, lim), empty_color=:white); border_limits!(ax, birds_g)
        ownS = lvl == "2" ? MW[3000.0].b2[k] : MW[3000.0].b15[k]
        jS = findfirst(p -> p.name == nm, R.J.probs); mS = jS === nothing ? nothing : R.L[jS]
        newS = lvl == "2" ? true : MW[3000.0].n15[k]
        panel!(fig[r, 2], cS, k, 10, ownS, mS, "strict (≥ 2 members, pieces ≥ 10 cells) " * note(ownS, mS, newS))
        ownM = lvl == "2" ? OM.b2[k] : OM.bf[k]
        jM = findfirst(s -> s.name == nm, OM.sp); mM = jM === nothing ? nothing : OM.L[jM]
        newM = lvl == "2" ? true : OM.nf[k]
        panel!(fig[r, 3], cM, k, 50, ownM, mM, "one member enough (pieces ≥ 50 cells) " * note(ownM, mM, newM))
    end
    Legend(fig[length(chunk) + 1, 1:3],
        [[PolyElement(; color=c) for c in catc]; LineElement(; color=:black, linewidth=2); LineElement(; color=:magenta, linewidth=2, linestyle=:dash)],
        ["A", "B", "A, piece too small", "B, piece too small", "unresolved", "its own line", "its line after merging"]; orientation=:horizontal, framevisible=false)
    save(joinpath(SCR, "figs", "cluster_sheet_$(pg).png"), fig)
end
println(cld(length(rows), perpage), " sheets")
