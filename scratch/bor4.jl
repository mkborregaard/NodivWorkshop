function lonsat(ls, lat)
    out = Float64[]
    for l in ls, i in 2:length(l)
        a, b = lonlat(l[i-1]), lonlat(l[i])
        (a[2] - lat) * (b[2] - lat) <= 0 && 105 < a[1] < 122 && push!(out, round(a[1]; digits=1))
    end
    out
end
for nm in ("1.5·11", "1.5·13", "2·6", "2·2")
    k = findfirst(p -> p.name == nm, R.J.probs)
    pre = nm[1:2] == "2·" ? MW[3000.0].b2[parse(Int, split(nm, "·")[2])] : MW[3000.0].b15[parse(Int, split(nm, "·")[2])]
    println(nm, ": unmerged lon at lat 0 / 3: ", lonsat(pre, 0), " / ", lonsat(pre, 3), "; joint: ", lonsat(R.L[k], 0), " / ", lonsat(R.L[k], 3))
end
