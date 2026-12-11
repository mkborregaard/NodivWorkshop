inb(q, b) = b[1] < lonlat(q)[1] < b[2] && b[3] < lonlat(q)[2] < b[4]
eth = (34, 46, 2, 14)
for (j, ls) in enumerate(R.L)
    n = count(q -> inb(q, eth), (q for l in ls for q in l))
    n > 3 && println(R.J.probs[j].name, ": ", n, " points in the Ethiopia box; members ", sps[j].cons.members[sps[j].k])
end
# Borneo: along the drawn Borneo line, which splits support it and why each is or isn't uncertain
sup, fst, S = border_support(R.J, R.L)
coords = coordinates(birds_g); ixx, iyy, gdx, gdy = grid_index(coords); nxx = maximum(ixx)
xlo_, ylo_ = minimum(coords[:, 1]) - gdx / 2, minimum(coords[:, 2]) - gdy / 2
cpos = Dict((ixx[i], iyy[i]) => i for i in axes(coords, 1))
cellat(x, y) = get(cpos, (mod1(floor(Int, (x - xlo_) / gdx) + 1, nxx), floor(Int, (y - ylo_) / gdy) + 1), 0)
k11 = findfirst(p -> p.name == "1.5·11", R.J.probs)
for (q, (l, i)) in enumerate(S[k11].segs)
    m = (R.L[k11][l][i] + R.L[k11][l][i-1]) / 2
    ll = lonlat(m)
    (108 < ll[1] < 120 && -4.5 < ll[2] < 7.5) || continue
    q % 4 == 0 || continue
    c = cellat(m...)
    v = S[k11].U[:, q]
    info = [string(R.J.probs[j].name, c > 0 ? "=" * string(sps[j].cons.split[c, sps[j].k]) : "", unc(j, v) ? "u" : "") for j in sup[k11][q]]
    @printf("lon %.1f lat %.1f cell %d: %s\n", ll..., c, join(info, " "))
end
