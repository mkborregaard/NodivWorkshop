MWJ = Dict{String,Any}()
function mwjoint(mw, tag; kw...)
    if !haskey(MWJ, "J$mw")
        MWJ["J$mw"] = joint_border_problem(MW[mw].splits, birds_g; bopts..., maxwater=mw)
    end
    Jm = MWJ["J$mw"]
    @time labs = joint_border_labels(Jm; kw...)
    L = joint_border_lines(Jm, labs)
    MWJ[tag] = (; J=Jm, L)
    sp, fi, S = border_support(Jm, L)
    st = border_support_stats(sp, fi, S)
    @printf("%s: %d splits, drawn %.0f km, %.1f%% shared, union %.0f km\n", tag, length(Jm.probs), st.total, 100st.shared, st.union)
    fig, = joint_border_map(Jm, L, birds_g; title="Consensus border lines, sea gaps up to $(Int(mw)) km: $tag")
    save(joinpath(SCR, "figs", "mwjoint_$tag.png"), fig)
end
let Jm = joint_border_problem(MW[3000.0].splits, birds_g; bopts..., maxwater=3000.0)
    MWJ["J3000.0"] = Jm
    sp, fi, S = border_support(Jm, joint_border_lines(Jm, joint_border_labels(Jm; merge_land=0)))
    st = border_support_stats(sp, fi, S)
    @printf("3000 unmerged: drawn %.0f km, %.1f%% shared, union %.0f km\n", st.total, 100st.shared, st.union)
end
mwjoint(3000.0, "3000_250_2000"; merge_land=250, merge_water=2000)
mwjoint(3000.0, "3000_halfwidth2"; merge=2)
