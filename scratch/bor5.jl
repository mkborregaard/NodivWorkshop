# Stretches of each split's own line (sea capped at 3000 km, no merging) that lie on land the split
# leaves unresolved, while both sides are reached only across sea (>= 100 km of sea each way)
let coords = coordinates(birds_g)
    ix, iy, gdx, gdy = grid_index(coords); nx = maximum(ix)
    xlo, ylo = minimum(coords[:, 1]) - gdx / 2, minimum(coords[:, 2]) - gdy / 2
    cellpos = Dict((ix[i], iy[i]) => i for i in axes(coords, 1))
    cell_at(x, y) = get(cellpos, (mod1(floor(Int, (x - xlo) / gdx) + 1, nx), floor(Int, (y - ylo) / gdy) + 1), 0)
    U = reduce(hcat, (_unitvec(P, coords[i, 1], coords[i, 2]) for i in axes(coords, 1)))
    function seakm(p, q)
        θ = acos(clamp(p' * q, -1, 1)); θ < 1e-9 && return 0.0
        n = max(1, ceil(Int, θ * EARTH_RADIUS_KM / (gdx / 4))); w = 0
        for t in ((1:n) .- 0.5) ./ n
            v = (sin((1 - t) * θ) .* p .+ sin(t * θ) .* q) ./ sin(θ)
            cell_at(_project(P, v)...) == 0 && (w += 1)
        end
        w * θ * EARTH_RADIUS_KM / n
    end
    tot = 0.0; totland = 0.0
    for s in MW[3000.0].splits
        A, B = split_sides(view(s.cons.split, :, s.k), ix, iy, nx; minpiece=10)
        tA, tB = KDTree(U[:, A]), KDTree(U[:, B])
        ls = startswith(s.name, "2·") ? MW[3000.0].b2[s.k] : MW[3000.0].b15[s.k]
        runs = Tuple{Float64,Vector{Tuple{Float64,Float64}}}[]
        for l in ls
            cur = 0.0; pts = Tuple{Float64,Float64}[]
            for i in 2:length(l)
                q = (l[i] + l[i-1]) / 2
                c = cell_at(q...)
                seg = norm(l[i] - l[i-1])
                c > 0 && (totland += seg)
                flag = false
                if c > 0 && s.cons.split[c, s.k] == 0
                    p = _unitvec(P, q...)
                    a = U[:, A[nn(tA, p)[1]]]; b = U[:, B[nn(tB, p)[1]]]
                    flag = seakm(p, a) >= 100 && seakm(p, b) >= 100
                end
                if flag
                    cur += seg; push!(pts, lonlat(q))
                else
                    cur > 200 && push!(runs, (cur, pts)); cur = 0.0; pts = Tuple{Float64,Float64}[]
                end
            end
            cur > 200 && push!(runs, (cur, pts))
        end
        for (len, pts) in runs
            tot += len
            @printf("%-7s %5.0f km  lon %4.0f..%4.0f  lat %4.0f..%4.0f\n", s.name, len, extrema(first.(pts))..., extrema(last.(pts))...)
        end
    end
    @printf("total %.0f km of %.0f km of line over land (%.1f%%)\n", tot, totland, 100tot / totland)
end
