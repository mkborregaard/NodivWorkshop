include(joinpath(WT, "joint_borders.jl"))
hbox = (20, 60, -5, 25)
fig = Figure(size=(2100, 900))
splitcols = cgrad([:royalblue, :gray75, :firebrick], 3; categorical=true)
for (r, k) in enumerate((33, 34))
    j = findfirst(p -> p.name == "1.5·$k", R.J.probs)
    v = [c15.coverage[i, k] == 0 ? NaN : c15.consensus[i, k] for i in axes(c15.consensus, 1)]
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
fig = mk("Consensus border lines, coloured by cluster (sea gaps up to 3000 km, merged within 2 band half-widths)")
save(joinpath(SCR, "figs", "colour_3000_halfwidth2.png"), fig)
fig = mk("South-east Asia"); limits!(fig.content[1], X(90), X(160), Y(-15), Y(25))
save(joinpath(SCR, "figs", "colour_3000_halfwidth2_seasia.png"), fig)
