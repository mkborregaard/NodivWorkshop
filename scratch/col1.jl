include(joinpath(WT, "joint_borders.jl"))
pal = cluster_colors(100)
R = MWJ["3000_halfwidth2"]; sps = MW[3000.0].splits
@assert [p.name for p in R.J.probs] == [s.name for s in sps]
n2 = length(regions_g.cons1.labels)
cols = [startswith(s.name, "2·") ? pal[s.cons.labels[s.k]] : pal[n2 + s.cons.labels[s.k]] for s in sps]
strg = [maximum(res_g.rms[m] for m in s.cons.members[s.k]) for s in sps]
lev = [startswith(s.name, "2·") ? 2 : 1 for s in sps]
@time unc = border_uncertain(sps, birds_g)
fig, = joint_border_map(R.J, R.L, birds_g; levels=lev, level_labels=["clusters at rms > 1.5", "clusters at rms > 2"],
    level_widths=(2.0, 3.2), colors=cols, strength=strg, uncertain=unc, labels=true, coast=CP,
    title="Consensus border lines, coloured by cluster (sea gaps up to 3000 km, merged within 2 band half-widths)")
save(joinpath(SCR, "figs", "colour_3000_halfwidth2.png"), fig)
