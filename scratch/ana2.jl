c15m1 = let div = divergent_nodes(res_g; by=:rms, threshold=1.5)
    sos_consensus(res_g, sos_clusters(sos_distances(res_g, div; minoverlap=3), div; simcut=0.6); minmembers=1, minsos=1.0, minagreement=0.75, minoverlap=3)
end
@assert c15m1.members == regions_g.cons2.members
b15m1 = border_lines(c15m1, birds_g; bopts...)
catcols = [:firebrick, :royalblue, RGBf(0.97, 0.66, 0.6), RGBf(0.65, 0.75, 0.95), :goldenrod, :gray80]
catlab = ["A", "B", "one member only, A sign", "one member only, B sign", "members disagree", "weak (|SOS| < 1)"]
fig = Figure(size=(2400, 1000))
for (r, k) in enumerate((34, 35))
    cons = regions_g.cons2
    cov = view(cons.coverage, :, k); c = view(cons.consensus, :, k); sp = view(cons.split, :, k); ag = view(cons.agreement, :, k)
    v = [cov[i] == 0 ? NaN : c[i] for i in eachindex(c)]
    lim = quantile(abs.(filter(!isnan, v)), 0.98)
    ax = Axis(fig[r, 1]; title="1.5·$k: consensus SOS (" * join(replace.(cons.members[k], "Node " => ""), ", ") * ")", aspect=DataAspect(), titlesize=12); hidedecorations!(ax)
    sitemap!(ax, v, birds_g; colormap=Reverse(:RdBu_9), colorrange=(-lim, lim), empty_color=:white); border_limits!(ax, birds_g)
    cat = map(eachindex(c)) do i
        cov[i] == 0 && return NaN
        sp[i] == 1 && return 1.0
        sp[i] == -1 && return 2.0
        abs(c[i]) < cons.minsos && return 6.0
        cov[i] < cons.minmembers && return c[i] > 0 ? 3.0 : 4.0
        return 5.0
    end
    ax = Axis(fig[r, 2]; title="why cells are unresolved (strict: ≥ 2 members, 75% agree, |SOS| ≥ 1); black: its line", aspect=DataAspect(), titlesize=12); hidedecorations!(ax)
    sitemap!(ax, cat, birds_g; colormap=cgrad(catcols, 6; categorical=true), colorrange=(0.5, 6.5), empty_color=:white)
    for l in MW[Inf].b15[k]; lines!(ax, l; color=:black, linewidth=2); end
    border_limits!(ax, birds_g)
    sv = [c15m1.coverage[i, k] == 0 ? NaN : Float64(c15m1.split[i, k]) for i in axes(c15m1.split, 1)]
    ax = Axis(fig[r, 3]; title="the same split with one member enough (minmembers = 1); black: its line", aspect=DataAspect(), titlesize=12); hidedecorations!(ax)
    sitemap!(ax, sv, birds_g; colormap=cgrad([:royalblue, :gray80, :firebrick], 3; categorical=true), colorrange=(-1.5, 1.5), empty_color=:white)
    b = b15m1[k]
    b === nothing || for l in b; lines!(ax, l; color=:black, linewidth=2); end
    border_limits!(ax, birds_g)
end
Legend(fig[3, 1:3], [PolyElement(; color=c) for c in catcols], catlab; orientation=:horizontal, framevisible=false)
save(joinpath(SCR, "figs", "unresolved_why_1.5_34_35.png"), fig)
# across all rms>1.5 clusters: resolved share with minmembers 1 vs 2
r2 = [count(!=(0), view(regions_g.cons2.split, :, k)) / count(>(0), view(regions_g.cons2.coverage, :, k)) for k in eachindex(regions_g.cons2.labels)]
r1 = [count(!=(0), view(c15m1.split, :, k)) / count(>(0), view(c15m1.coverage, :, k)) for k in eachindex(c15m1.labels)]
@printf("rms>1.5 clusters: median share of covered cells resolved: %.0f%% with >= 2 members, %.0f%% with 1\n", 100median(r2), 100median(r1))
