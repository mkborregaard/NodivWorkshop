c15 = regions_g.cons2
if false; for k in (33, 34)
    println("\n1.5·$k")
    for (m, o) in zip(c15.members[k], c15.orientation[k])
        println("  ", m, " (rms ", round(res_g.rms[m]; digits=2), ", orientation ", o, "): ", describe_clade(m))
        for c in getchildren(tree, m)
            println("      daughter ", getnodename(tree, c), ": ", describe_clade(getnodename(tree, c)))
        end
    end
end
end; end
hbox = (20, 60, -5, 25)
fig = Figure(size=(2100, 900))
splitcols = cgrad([:royalblue, :gray75, :firebrick], 3; categorical=true)
for (r, k) in enumerate((33, 34))
    j = findfirst(p -> p.name == "1.5·$k", R.J.probs)
    v = c15.consensus[:, k]; v = [c15.coverage[i, k] == 0 ? NaN : v[i] for i in eachindex(v)]
    lim = quantile(abs.(filter(!isnan, v)), 0.98)
    ax = Axis(fig[r, 1]; title="1.5·$k: consensus SOS (red: A, the first member's first daughter over-represented)", aspect=DataAspect(), titlesize=12)
    hidedecorations!(ax)
    sitemap!(ax, v, birds_g; colormap=Reverse(:RdBu_9), colorrange=(-lim, lim), empty_color=:white)
    for l in MW[3000.0].b15[k]; lines!(ax, l; color=:black, linewidth=1.5); end
    border_limits!(ax, birds_g)
    sv = [c15.coverage[i, k] == 0 ? NaN : Float64(c15.split[i, k]) for i in axes(c15.split, 1)]
    for (cix, (lims, t)) in enumerate(((nothing, "split: A red, B blue, unresolved grey; black: own line, purple: merged line"), (hbox, "Horn of Africa")))
        ax = Axis(fig[r, cix + 1]; title=t, aspect=DataAspect(), titlesize=12); hidedecorations!(ax)
        sitemap!(ax, sv, birds_g; colormap=splitcols, colorrange=(-1.5, 1.5), empty_color=:white)
        for l in COAST; lines!(ax, l; color=:gray30, linewidth=0.5); end
        for l in MW[3000.0].b15[k]; lines!(ax, l; color=:black, linewidth=2); end
        for l in R.L[j]; lines!(ax, l; color=:purple, linewidth=2, linestyle=:dash); end
        lims === nothing ? border_limits!(ax, birds_g) : limits!(ax, X(lims[1]), X(lims[2]), Y(lims[3]), Y(lims[4]))
    end
end
colsize!(fig.layout, 3, Relative(0.22))
save(joinpath(SCR, "figs", "ethiopia_loop_1.5_33_34.png"), fig)
#=
for ms in (100, 50, 1)
    u2 = border_uncertain(sps, birds_g; minsea=ms)
    tot = 0.0
    for (k, s) in enumerate(S), q in eachindex(s.segs)
        fst[k][q] && all(j -> u2(j, s.U[:, q]), sup[k][q]) && (tot += s.lens[q])
    end
    b = count(q -> fst[k11][q] && all(j -> u2(j, S[k11].U[:, q]), sup[k11][q]) && 108 < lonlat(Point2f(_project(P, S[k11].U[:, q])...))[1] < 120, eachindex(S[k11].segs))
    @printf("minsea %d km: %.0f km dotted in all; Borneo line segments dotted %d of %d\n", ms, tot, b, length(S[k11].segs))
end
=#
include(joinpath(WT, "joint_borders.jl"))
fig = mk("Consensus border lines, coloured by cluster (sea gaps up to 3000 km, merged within 2 band half-widths)")
save(joinpath(SCR, "figs", "colour_3000_halfwidth2.png"), fig)
fig = mk("South-east Asia"); limits!(fig.content[1], X(90), X(160), Y(-15), Y(25))
save(joinpath(SCR, "figs", "colour_3000_halfwidth2_seasia.png"), fig)
