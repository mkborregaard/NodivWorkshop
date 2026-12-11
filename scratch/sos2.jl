JS, spall, nfS = SOSG["J"], SOSG["sp"], SOSG["nf"]
n1 = count(s -> s.cons === M1.cons1, spall)
kp = [trues(n1); nfS]
JK = (; JS..., probs=JS.probs[kp])
spk = spall[kp]
@time LJ = joint_border_lines(JK, sos_sign_labels(JK; λ=300.0, pullr=300.0))
SOSG["kp"], SOSG["LJ"] = kp, LJ
global st = sosign_stats(JK, LJ)
@printf("joint λ 300: %d splits, drawn %.0f km, %.1f%% shared, union %.0f km, pieces median %.0f, closed loops %d\n", length(spk), st.total, 100st.shared, st.union, median(length.(LJ)), closedn(LJ))
cl = [s.cons === M1.cons1 ? pal[s.cons.labels[s.k]] : pal[n1 + s.cons.labels[s.k]] for s in spk]
sg = [maximum(res_g.rms[m] for m in s.cons.members[s.k]) for s in spk]
lv = [s.cons === M1.cons1 ? 2 : 1 for s in spk]
function mks(L, t)
    return joint_border_map(JK, L, birds_g; levels=lv, level_labels=["clusters at rms > 1.5", "clusters at rms > 2"],
        level_widths=(2.0, 3.2), colors=cl, strength=sg, labels=true, coast=CP, title=t)[1]
end
for (tag, L, t) in (("raw", SOSG["L0"][kp], "Where the consensus SOS changes sign (smoothed 2 cells; no merging)"),
                    ("own300", SOSG["Li"][kp], "Sign change, each cluster on its own: side cost |SOS|, length cost 300 SOS·km"),
                    ("joint300", LJ, "Sign change, merged: side cost |SOS|, cost 300 SOS·km per km of drawn border (shared once)"))
    save(joinpath(SCR, "figs", "sosign_$tag.png"), mks(L, t))
    f = mks(L, "South-east Asia"); limits!(f.content[1], X(90), X(160), Y(-15), Y(25))
    save(joinpath(SCR, "figs", "sosign_$(tag)_seasia.png"), f)
    f = mks(L, "Africa"); limits!(f.content[1], X(-20), X(55), Y(-36), Y(25))
    save(joinpath(SCR, "figs", "sosign_$(tag)_africa.png"), f)
end
