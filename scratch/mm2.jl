sp_m, fi_m, S_m = border_support(JM, LM); st = border_support_stats(sp_m, fi_m, S_m)
@printf("half-width merge 2: drawn %.0f km, %.1f%% shared, union %.0f km\n", st.total, 100st.shared, st.union)
jldsave(joinpath(SCR, "mm1_results.jld2"); LM, names=[s.name for s in spm])
colsm = [startswith(s.name, "2·") ? pal[s.cons.labels[s.k]] : pal[n2 + s.cons.labels[s.k]] for s in spm]
strgm = [maximum(res_g.rms[m] for m in s.cons.members[s.k]) for s in spm]
levm = [startswith(s.name, "2·") ? 2 : 1 for s in spm]
uncm = border_uncertain(spm, birds_g)
mkm(t) = joint_border_map(JM, LM, birds_g; levels=levm, level_labels=["clusters at rms > 1.5", "clusters at rms > 2"],
    level_widths=(2.0, 3.2), colors=colsm, strength=strgm, uncertain=uncm, labels=true, coast=CP, title=t)[1]
fig = mkm("One member enough: consensus border lines coloured by cluster (sea gaps up to 3000 km, merged within 2 band half-widths)")
save(joinpath(SCR, "figs", "colour_onemember.png"), fig)
fig = mkm("One member enough: south-east Asia"); limits!(fig.content[1], X(90), X(160), Y(-15), Y(25))
save(joinpath(SCR, "figs", "colour_onemember_seasia.png"), fig)
# per-split unmerged overlay, for reference
fig = border_overlay([(; name="2", cons=M1.cons1, lines=b2m, keep=nothing, linewidth=3.5),
    (; name="1.5", cons=M1.cons2, lines=b15m, keep=n15m, linewidth=1.5)], birds_g;
    title="One member enough: borders of the consensus SOS splits, no merging (sea gaps up to 3000 km)")
save(joinpath(SCR, "figs", "overlay_onemember.png"), fig)
