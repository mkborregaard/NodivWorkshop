include(joinpath(WT, "joint_borders.jl"))
CP = [Makie.Polygon(r) for r in COAST if length(r) > 3]
R = MWJ["3000_halfwidth2"]
lev = [startswith(p.name, "2·") ? 2 : 1 for p in R.J.probs]
fig, = joint_border_map(R.J, R.L, birds_g; levels=lev, level_labels=["clusters at rms > 1.5", "clusters at rms > 2"], coast=CP,
    title="Consensus border lines (sea gaps up to 3000 km, merged within 2 band half-widths)")
save(joinpath(SCR, "figs", "twowidth_3000_halfwidth2.png"), fig)
fig, = joint_border_map(R.J, R.L, birds_g; levels=lev, level_labels=["clusters at rms > 1.5", "clusters at rms > 2"],
    title="Consensus border lines (sea gaps up to 3000 km, merged within 2 band half-widths), grid cells")
save(joinpath(SCR, "figs", "twowidth_3000_halfwidth2_cells.png"), fig)

# South-east Asia: grid cells vs coastline, the Borneo splits
coords = coordinates(birds_g); _, _, gdx, gdy = grid_index(coords)
box = (90, 160, -15, 25)
inb(x, y) = X(box[1]) - gdx < x < X(box[2]) + gdx && Y(box[3]) - gdy < y < Y(box[4]) + gdy
cellrects(idx) = [Rect2f(coords[i, 1] - gdx / 2, coords[i, 2] - gdy / 2, gdx, gdy) for i in idx]
incells = [i for i in axes(coords, 1) if inb(coords[i, 1], coords[i, 2])]
function boxax(pos, t)
    ax = Axis(pos; title=t, aspect=DataAspect()); hidedecorations!(ax)
    limits!(ax, X(box[1]), X(box[2]), Y(box[3]), Y(box[4])); ax
end
coastlines!(ax) = for r in COAST; lines!(ax, r; color=:black, linewidth=0.7); end
fig = Figure(size=(1800, 1150))
ax = boxax(fig[1, 1], "Grid cells (grey) and the coastline")
poly!(ax, cellrects(incells); color=:gray80, strokecolor=:white, strokewidth=0.3); coastlines!(ax)
ax = boxax(fig[1, 2], "Lines of single splits crossing Borneo (no merging, no cap)")
poly!(ax, cellrects(incells); color=:gray90); coastlines!(ax)
bsplits = [("2·2", MW[Inf].b2[2]), ("2·6", MW[Inf].b2[6]), ("1.5·11", MW[Inf].b15[11]), ("1.5·13", MW[Inf].b15[13]), ("1.5·17", MW[Inf].b15[17])]
for (c, (nm, ls)) in enumerate(bsplits)
    col = Makie.wong_colors()[c]; first_ = true
    for l in ls
        lines!(ax, l; color=col, linewidth=2.5, label=first_ ? nm : nothing); first_ = false
    end
end
axislegend(ax; position=:lt)
c11 = regions_g.cons2; s11 = view(c11.split, :, 11)
ax = boxax(fig[2, 1], "Split 1.5·11: side A (red), side B (blue), unresolved (grey)")
for (v, col) in ((1, :tomato), (-1, :steelblue), (0, :gray80))
    poly!(ax, cellrects([i for i in incells if s11[i] == v && (v != 0 || c11.coverage[i, 11] >= c11.minmembers)]); color=col)
end
coastlines!(ax)
ax = boxax(fig[2, 2], "Joint lines, sea up to 3000 km, half-width merge 2")
poly!(ax, cellrects(incells); color=:gray90); coastlines!(ax)
for (k, ls) in enumerate(R.L), l in ls
    lines!(ax, l; color=lev[k] == 2 ? :black : :royalblue, linewidth=lev[k] == 2 ? 3 : 1.5)
end
for (k, ls) in enumerate(R.L)
    pts = [q for l in ls for q in l if X(box[1]) < q[1] < X(box[2]) && Y(box[3]) < q[2] < Y(box[4])]
    length(pts) > 5 && text!(ax, pts[cld(length(pts), 2)]; text=R.J.probs[k].name, fontsize=11)
end
save(joinpath(SCR, "figs", "seasia_borneo.png"), fig)
# how much of the grid in SE Asia is sea?
nsea = 0
for i in incells
    lon, lat = (coords[i, 1] - P.a) / P.b, asind(clamp((coords[i, 2] - P.c) / P.d, -1, 1))
end
println("cells in box: ", length(incells))
