tree = load("/Users/cvg147/Documents/github/NodivWorkshop/data/objects.jld2", "tree")
tr = traits(birds_g)
fam = Dict(tr.name .=> tr.Family1); ord = Dict(tr.name .=> tr.Order1)
lonlat(q) = ((q[1] - P.a) / P.b, asind(clamp((q[2] - P.c) / P.d, -1, 1)))
function describe_clade(n)
    tips = [getnodename(tree, t) for t in getdescendants(tree, n) if isleaf(tree, t)]
    isleaf(tree, n) && (tips = [n])
    tips = filter(t -> haskey(fam, t), tips)
    fc = Dict{String,Int}(); for t in tips; fc[fam[t]] = get(fc, fam[t], 0) + 1; end
    oc = Dict{String,Int}(); for t in tips; oc[ord[t]] = get(oc, ord[t], 0) + 1; end
    top(d) = join(["$k $v" for (k, v) in sort(collect(d); by=last, rev=true)[1:min(3, end)]], ", ")
    "$(length(tips)) spp; orders: $(top(oc)); families: $(top(fc))"
end
for (nm, cons, B, k) in (("2", regions_g.cons1, MW[Inf].b2, 2), ("2", regions_g.cons1, MW[Inf].b2, 6), ("1.5", regions_g.cons2, MW[Inf].b15, 11), ("1.5", regions_g.cons2, MW[Inf].b15, 13), ("1.5", regions_g.cons2, MW[Inf].b15, 17))
    pts = [lonlat(q) for l in B[k] for q in l if inbox(q)]
    @printf("\n%s·%d: in box lon %.0f–%.0f, lat %.0f–%.0f\n", nm, k, extrema(first.(pts))..., extrema(last.(pts))...)
    for (m, o) in zip(cons.members[k], cons.orientation[k])
        ch = getchildren(tree, m)
        println("  ", m, " (orientation ", o, "): ", describe_clade(m))
        for c in ch
            println("      daughter ", getnodename(tree, c), ": ", describe_clade(getnodename(tree, c)))
        end
    end
end
