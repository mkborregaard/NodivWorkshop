cons_mm(T, mm) = let div = divergent_nodes(res_g; by=:rms, threshold=T)
    sos_consensus(res_g, sos_clusters(sos_distances(res_g, div; minoverlap=3), div; simcut=0.6); minmembers=mm, minsos=1.0, minagreement=0.75, minoverlap=3)
end
M1 = (; cons1=cons_mm(2, 1), cons2=c15m1)
haslines(l) = l !== nothing && !isempty(l)
b2m = border_lines(M1.cons1, birds_g; bopts..., maxwater=3000.0)
b15m = border_lines(M1.cons2, birds_g; bopts..., maxwater=3000.0)
n15m, _ = new_splits(b15m, b2m)
spm = [[(; cons=M1.cons1, k, name="2·$k") for k in eachindex(b2m) if haslines(b2m[k])];
       [(; cons=M1.cons2, k, name="1.5·$k") for k in eachindex(b15m) if n15m[k]]]
len(ls) = haslines(ls) ? sum(_line_length, ls) : 0.0
@printf("one member: rms>2 with lines %d/%d, new rms>1.5 %d, splits %d, drawn %.0f km\n", count(haslines, b2m), length(b2m), count(n15m), length(spm), sum(len, b2m) + sum(len.(b15m[n15m]); init=0.0))
println("  splits: ", join([s.name for s in spm], " "))
println("  strict had: ", join([s.name for s in MW[3000.0].splits], " "))
for (nm, cA, cB) in (("rms>2", regions_g.cons1, M1.cons1), ("rms>1.5", regions_g.cons2, M1.cons2))
    sh(c) = median([count(!=(0), view(c.split, :, k)) / max(count(>(0), view(c.coverage, :, k)), 1) for k in eachindex(c.labels)])
    @printf("  %s median share of covered cells resolved: strict %.0f%%, one member %.0f%%\n", nm, 100sh(cA), 100sh(cB))
end
@time JM = joint_border_problem(spm, birds_g; bopts..., maxwater=3000.0)
let L = joint_border_lines(JM, joint_border_labels(JM; merge_land=0))
    sp_, fi_, S_ = border_support(JM, L); st = border_support_stats(sp_, fi_, S_)
    @printf("unmerged: drawn %.0f km, %.1f%% shared, union %.0f km\n", st.total, 100st.shared, st.union)
end
@time labsM = joint_border_labels(JM; merge=2)
LM = joint_border_lines(JM, labsM)
let sp_, fi_, S_ = border_support(JM, LM); st = border_support_stats(sp_, fi_, S_)
    @printf("half-width merge 2: drawn %.0f km, %.1f%% shared, union %.0f km\n", st.total, 100st.shared, st.union)
end
jldsave(joinpath(SCR, "mm1_results.jld2"); LM, names=[s.name for s in spm])
