include(joinpath(SCR, "sosign_defs.jl"))
@time LJ2 = joint_border_lines(JK, sos_sign_labels(JK; λ=200.0, μ=100.0, pullr=300.0))
SOSG["LJ2"] = LJ2
global st = sosign_stats(JK, LJ2)
@printf("joint own 100 + shared 200: drawn %.0f km, %.1f%% shared, union %.0f km, pieces median %.0f, closed loops %d\n", st.total, 100st.shared, st.union, median(length.(LJ2)), closedn(LJ2))
global st = sosign_stats(JK, SOSG["Li"][kp])
@printf("own 300 on the same 43: drawn %.0f km, %.1f%% shared, union %.0f km\n", st.total, 100st.shared, st.union)
t = "Sign change, merged: side cost |SOS|; each cluster pays 100 SOS·km per km of its border, plus 200 per km of drawn border shared once"
save(joinpath(SCR, "figs", "sosign_joint_own100_shared200.png"), mks(LJ2, t))
f = mks(LJ2, "South-east Asia"); limits!(f.content[1], X(90), X(160), Y(-15), Y(25))
save(joinpath(SCR, "figs", "sosign_joint_own100_shared200_seasia.png"), f)
f = mks(LJ2, "Africa"); limits!(f.content[1], X(-20), X(55), Y(-36), Y(25))
save(joinpath(SCR, "figs", "sosign_joint_own100_shared200_africa.png"), f)
