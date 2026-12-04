include(joinpath(WT, "joint_borders.jl"))
mk(t) = joint_border_map(R.J, R.L, birds_g; levels=lev, level_labels=["clusters at rms > 1.5", "clusters at rms > 2"],
    level_widths=(2.0, 3.2), colors=cols, strength=strg, uncertain=unc, labels=true, coast=CP, title=t)[1]
fig = mk("Consensus border lines, coloured by cluster (sea gaps up to 3000 km, merged within 2 band half-widths)")
save(joinpath(SCR, "figs", "colour_3000_halfwidth2.png"), fig)
fig = mk("South-east Asia")
limits!(fig.content[1], X(90), X(160), Y(-15), Y(25))
save(joinpath(SCR, "figs", "colour_3000_halfwidth2_seasia.png"), fig)
