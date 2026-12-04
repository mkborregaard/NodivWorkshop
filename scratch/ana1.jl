# Per cluster: how much of its consensus SOS pattern the split resolves, why the rest is
# unresolved, and how much of the edge of each resolved side its own line outlines
crd = coordinates(birds_g); ixa, iya, gdx_, _ = grid_index(crd); nxa = maximum(ixa)
cposa = Dict((ixa[i], iya[i]) => i for i in axes(crd, 1))
Ua = reduce(hcat, (_unitvec(P, crd[i, 1], crd[i, 2]) for i in axes(crd, 1)))
nbrs = [filter(>(0), [get(cposa, (mod1(ixa[i] + a, nxa), iya[i] + b), 0) for (a, b) in ((1, 0), (-1, 0), (0, 1), (0, -1))]) for i in axes(crd, 1)]
ROWS = []
for (lvl, cons, B) in (("2", regions_g.cons1, MW[Inf].b2), ("1.5", regions_g.cons2, MW[Inf].b15))
    for k in eachindex(cons.labels)
        cov = view(cons.coverage, :, k); c = view(cons.consensus, :, k); sp = view(cons.split, :, k); ag = view(cons.agreement, :, k)
        covd = findall(>(0), cov)
        isempty(covd) && continue
        mass = sum(abs(c[i]) for i in covd)
        strong = [i for i in covd if abs(c[i]) >= cons.minsos]
        res = [i for i in covd if sp[i] != 0]
        massres = sum((abs(c[i]) for i in res); init=0.0)
        s1 = count(i -> sp[i] == 0 && cov[i] < cons.minmembers, strong)
        sd = count(i -> sp[i] == 0 && cov[i] >= cons.minmembers && ag[i] < cons.minagreement, strong)
        # edges of the resolved sides, on land, and whether the split's own line outlines them
        lines_ = B[k]
        haslines = lines_ !== nothing && !isempty(lines_)
        ltree = haslines ? KDTree(reduce(hcat, [_unitvec(P, q...) for l in lines_ for q in l])) : nothing
        nedge = 0; nout = 0
        for s in (1, -1)
            oth = findall(==(-s), sp)
            otree = isempty(oth) ? nothing : KDTree(Ua[:, oth])
            for i in findall(==(s), sp), j in nbrs[i]
                sp[j] == s && continue
                nedge += 1
                (ltree === nothing || otree === nothing) && continue
                dl = _arc_km(nn(ltree, Ua[:, i])[2]); do_ = _arc_km(nn(otree, Ua[:, i])[2])
                dl <= do_ / 2 + 2gdx_ && (nout += 1)
            end
        end
        push!(ROWS, (; name="$lvl·$k", members=length(cons.members[k]), covered=length(covd),
            resolved=length(res) / length(covd), massres=massres / mass,
            strongun=(length(strong) - count(i -> sp[i] != 0, strong)) / max(length(strong), 1),
            single=s1 / max(length(strong), 1), disagree=sd / max(length(strong), 1),
            outlined=nedge == 0 ? NaN : nout / nedge, haslines))
    end
end
println("name     n  covered resolved  |SOS|inres  strong-unres (1 member / disagree)  edge-outlined  lines")
for r in ROWS
    @printf("%-7s %2d  %6d   %5.0f%%     %5.0f%%        %5.0f%%  (%4.0f%% / %4.0f%%)         %5.0f%%     %s\n", r.name, r.members, r.covered, 100r.resolved, 100r.massres, 100r.strongun, 100r.single, 100r.disagree, 100r.outlined, r.haslines)
end
med(f) = round(Int, 100 * median(filter(!isnan, [f(r) for r in ROWS])))
println("medians: resolved ", med(r -> r.resolved), "%, |SOS| in resolved ", med(r -> r.massres), "%, strong unresolved ", med(r -> r.strongun), "%, of which single member ", med(r -> r.single), "%, outlined ", med(r -> r.outlined), "%")
println("clusters with < 50% of |SOS| resolved: ", count(r -> r.massres < 0.5, ROWS), " of ", length(ROWS))
println("clusters with < 50% of side edges outlined: ", count(r -> r.outlined < 0.5, ROWS), " of ", count(r -> !isnan(r.outlined), ROWS))
