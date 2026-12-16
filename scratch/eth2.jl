U_ = reduce(hcat, (_unitvec(P, coords[i, 1], coords[i, 2]) for i in axes(coords, 1)))
function why(j, lon, lat)
    s = sps[j]
    A, B = split_sides(view(s.cons.split, :, s.k), ixx, iyy, nxx; minpiece=10)
    v = _unitvec(P, X(lon), Y(lat))
    for (nm, side) in (("A", A), ("B", B))
        t = KDTree(U_[:, side]); i = side[nn(t, v)[1]]
        cl = lonlat(Point2f(coords[i, 1], coords[i, 2]))
        @printf("   %s nearest %s cell at lon %.1f lat %.1f\n", R.J.probs[j].name, nm, cl...)
    end
end
for (lon, lat) in ((113.0, 0.6), (115.0, 2.3), (117.4, 4.9))
    println("point $lon, $lat:")
    why(k11, lon, lat); why(findfirst(p -> p.name == "1.5·13", R.J.probs), lon, lat)
end
