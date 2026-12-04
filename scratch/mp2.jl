function run_joint(cons1, cons2, fine, mp, tag, title; kw=(; merge=2))
    b2 = border_lines(cons1, birds_g; bopts..., minpiece=mp, maxwater=3000.0)
    bf = border_lines(cons2, birds_g; bopts..., minpiece=mp, maxwater=3000.0)
    nf, _ = new_splits(bf, b2)
    sp = [[(; cons=cons1, k, name="2·$k") for k in eachindex(b2) if haslines(b2[k])];
          [(; cons=cons2, k, name="$fine·$k") for k in eachindex(bf) if nf[k]]]
    Jx = joint_border_problem(sp, birds_g; bopts..., minpiece=mp, maxwater=3000.0)
    s0 = border_support_stats(border_support(Jx, joint_border_lines(Jx, joint_border_labels(Jx; merge_land=0)))...)
    @time L = joint_border_lines(Jx, joint_border_labels(Jx; kw...))
    st = border_support_stats(border_support(Jx, L)...)
    @printf("%s: %d splits (rms>2 %d, new rms>%s %d); unmerged %.0f km; merged drawn %.0f km, %.1f%% shared, union %.0f km; closed loops %d\n",
        tag, length(sp), count(haslines, b2), fine, count(nf), s0.union, st.total, 100st.shared, st.union, closedn(L))
    cl = [s.cons === cons1 ? pal[s.cons.labels[s.k]] : pal[length(cons1.labels) + s.cons.labels[s.k]] for s in sp]
    sg = [maximum(res_g.rms[m] for m in s.cons.members[s.k]) for s in sp]
    lv = [s.cons === cons1 ? 2 : 1 for s in sp]
    un = border_uncertain(sp, birds_g; minpiece=mp)
    mkx(t) = joint_border_map(Jx, L, birds_g; levels=lv, level_labels=["clusters at rms > $fine", "clusters at rms > 2"],
        level_widths=(2.0, 3.2), colors=cl, strength=sg, uncertain=un, labels=true, coast=CP, title=t)[1]
    save(joinpath(SCR, "figs", "colour_$tag.png"), mkx(title))
    f = mkx("South-east Asia"); limits!(f.content[1], X(90), X(160), Y(-15), Y(25))
    save(joinpath(SCR, "figs", "colour_$(tag)_seasia.png"), f)
    return (; sp, Jx, L, b2, bf, nf)
end
RUN = Dict{String,Any}()
RUN["m1_p50"] = run_joint(M1.cons1, M1.cons2, "1.5", 50, "onemember_p50",
    "One member enough, side pieces of at least 50 cells: consensus border lines (sea gaps up to 3000 km, merged within 2 band half-widths)")
