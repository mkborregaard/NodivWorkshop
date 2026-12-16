c1, c2 = M1.cons1, M1.cons2
nfree = [count(p.free) for p in JS.probs]
@printf("free nodes per split: median %.0f, max %d of %d
", median(nfree), maximum(nfree), length(JS.probs[1].free))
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
