include(joinpath(SCR, "sosign_defs.jl"))
c1, c2 = M1.cons1, M1.cons2
spall = [[(; cons=c1, k, name="2·$k") for k in eachindex(c1.labels)];
         [(; cons=c2, k, name="1.5·$k") for k in eachindex(c2.labels)]]
@time JS = sos_sign_problem(spall, birds_g)
@printf("free nodes per split: median %.0f, max %d of %d\n", median(count.(p -> p.free, JS.probs)), maximum(count(p.free) for p in JS.probs), length(JS.probs[1].free))
@time L0 = joint_border_lines(JS, sos_sign_labels(JS; λ=0))
@time Li = joint_border_lines(JS, sos_sign_labels(JS; λ=300.0, joint=false))
for (nm, L) in (("raw sign change", L0), ("own length only, λ 300", Li))
    st = sosign_stats(JS, L)
    @printf("%s: drawn %.0f km, %.1f%% shared, union %.0f km, pieces median %.0f, closed loops %d\n", nm, st.total, 100st.shared, st.union, median(length.(L)), closedn(L))
end
n1 = length(c1.labels)
nfS, bestS = new_splits(Li[n1+1:end], Li[1:n1])
println("rms>1.5 repeats of rms>2 (own-length lines): ", [spall[n1+i].name for i in findall(.!nfS)])
SOSG = Dict{String,Any}("J" => JS, "sp" => spall, "L0" => L0, "Li" => Li, "nf" => nfS)
