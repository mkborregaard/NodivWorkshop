# Digression: lines where the consensus SOS changes sign, merged with a side cost of |SOS|.
# No A / B / unresolved classes. Uses the geometry and solver pieces of joint_borders.jl.

"""
Per split: S = consensus SOS on covered land nodes (blurred by `smooth` cells, normalised
over covered nodes), 0 at sea and on uncovered land. Start labels: sign of S on covered
land, nearest-cell sign (Voronoi) elsewhere. Side cost of a wrong node: |S| * area.
"""
function sos_sign_problem(
    splits,
    assemblage;
    smooth=2,
    band=1500.0,
    maxdetour=1.15,
    maxland=2000,
    maxwater=3000.0,
    refine=2,
    landsigma=1.5,
    minn=1,
)
    coords = coordinates(assemblage)
    ix, iy, dx, dy = grid_index(coords)
    nx = maximum(ix)
    proj = grid_projection(assemblage)
    xlo, ylo = minimum(coords[:, 1]) - dx / 2, minimum(coords[:, 2]) - dy / 2
    xhi = xlo + nx * dx
    cellpos = Dict((ix[i], iy[i]) => i for i in axes(coords, 1))
    function cell_at(x, y)
        key = (mod1(floor(Int, (x - xlo) / dx) + 1, nx), floor(Int, (y - ylo) / dy) + 1)
        return get(cellpos, key, 0)
    end
    U = reduce(hcat, (_unitvec(proj, coords[i, 1], coords[i, 2]) for i in axes(coords, 1)))
    hx, hy = dx / refine, dy / refine
    xs = [xlo + (k - 0.5) * hx for k in 1:(nx * refine)]
    ybot = max(ylo - 5dy, proj.c - proj.d * sind(88))
    ytop = min(ylo + maximum(iy) * dy + 5dy, proj.c + proj.d * sind(88))
    ys = collect(ybot:hy:ytop)
    nodes = [_unitvec(proj, x, y) for x in xs, y in ys]
    NU = reduce(hcat, vec(nodes))
    nodecell = [cell_at(x, y) for x in xs, y in ys]
    W, area = _edge_weights(proj, ys, hx, hy)
    step = dx / 4
    slack = (smooth + 1) * dx / EARTH_RADIUS_KM
    land = _gauss_blur(Float64.(nodecell .> 0), landsigma * refine)
    nxr, nyr = size(nodecell)
    CI = CartesianIndices(nodecell)
    probs = map(splits) do s
        cons, k = s.cons, s.k
        v = view(cons.consensus, :, k)
        n = view(cons.coverage, :, k)
        cov(i) = i > 0 && n[i] >= minn && !isnan(v[i])
        covnode = cov.(nodecell)
        S0 = [covnode[I] ? v[nodecell[I]] : 0.0 for I in CI]
        num = _gauss_blur(S0, smooth * refine)
        den = _gauss_blur(Float64.(covnode), smooth * refine)
        S = [covnode[I] ? num[I] / den[I] : 0.0 for I in CI]
        A = [i for i in axes(coords, 1) if cov(i) && v[i] > 0]
        B = [i for i in axes(coords, 1) if cov(i) && v[i] < 0]
        treeA, treeB = KDTree(U[:, A]), KDTree(U[:, B])
        dA = map(p -> _arc_km(nn(treeA, p)[2]), nodes)
        dB = map(p -> _arc_km(nn(treeB, p)[2]), nodes)
        lab0 = [covnode[I] ? S[I] > 0 : dA[I] < dB[I] for I in CI]
        # nodes within `band` km of the starting border are free
        bnd = Int[]
        LI = LinearIndices(lab0)
        for j in 1:nyr, i in 1:nxr
            (lab0[i, j] != lab0[mod1(i + 1, nxr), j] ||
             (j < nyr && lab0[i, j] != lab0[i, j + 1])) && push!(bnd, LI[i, j])
        end
        free = falses(size(lab0))
        if !isempty(bnd)
            tb = KDTree(NU[:, bnd])
            for I in eachindex(free)
                free[I] = _arc_km(nn(tb, view(NU, :, I))[2]) <= band
            end
        end
        function path_km(p, q)
            θ = acos(clamp(p' * q, -1, 1))
            θ < 1e-9 && return 0.0, 0.0
            m = max(1, ceil(Int, θ * EARTH_RADIUS_KM / step))
            c, w = 0, 0
            for t in ((1:m) .- 0.5) ./ m
                u = (sin((1 - t) * θ) .* p .+ sin(t * θ) .* q) ./ sin(θ)
                i = cell_at(_project(proj, u)...)
                i == 0 && (w += 1)
                i > 0 && !cov(i) && (c += 1)
            end
            return (c, w) .* (θ * EARTH_RADIUS_KM / m)
        end
        function keep(pt)
            p = _unitvec(proj, pt[1], pt[2])
            ia, _ = nn(treeA, p)
            ib, _ = nn(treeB, p)
            a, b = U[:, A[ia]], U[:, B[ib]]
            da, db = acos(clamp(a' * p, -1, 1)), acos(clamp(b' * p, -1, 1))
            da + db <= maxdetour * acos(clamp(a' * b, -1, 1)) + slack || return false
            (la, wa), (lb, wb) = path_km(p, a), path_km(p, b)
            return la + lb <= maxland && wa + wb <= maxwater
        end
        mask = falses(size(lab0))
        for I in findall(free)
            mask[I] = keep((xs[I[1]], ys[I[2]]))
        end
        fixed = Int8[free[I] ? 0 : (lab0[I] ? 1 : -1) for I in CI]
        return (;
            name=s.name,
            F=-S,
            h=ones(Float32, size(S)),
            nmembers=length(cons.members[k]),
            fixed,
            free,
            mask,
            keep,
            lab0,
        )
    end
    return (; xs, ys, xlo, xhi, dx, hx, hy, W, area, probs, proj, refine, land, NU)
end

"""
Labels minimising Σ |S| * area over wrong nodes + λ * union length of drawn borders (and λ
per split for undrawn ones). λ in SOS·km. `joint=false` solves each split on its own (its
own length only). Pull radius `pullr` km in the first sweeps, as in joint_border_labels.
"""
function sos_sign_labels(
    J; λ=300.0, μ=0.0, pullr=300.0, pull=(0.8, 0.6, 0.4, 0.2), maxsweeps=15, joint=true
)
    if !joint
        return [only(sos_sign_labels((; J..., probs=[p]); λ, pull=(), maxsweeps=1))
                for p in J.probs]
    end
    nxr, nyr = size(J.probs[1].F)
    labs = [copy(p.lab0) for p in J.probs]
    λ == 0 && return labs
    cnt = [zeros(Int, nxr, nyr) for _ in 1:4]
    for (p, lab) in zip(J.probs, labs)
        _add_counts!(cnt, p, lab, 1)
    end
    idmap = zeros(Int, nxr, nyr)
    LI = LinearIndices((nxr, nyr))
    for (sweep, ρ) in enumerate([collect(Float64, pull); zeros(maxsweeps)])
        changed = 0
        for (k, p) in enumerate(J.probs)
            lab = labs[k]
            _add_counts!(cnt, p, lab, -1)
            tree = nothing
            if ρ > 0
                pts = [LI[i, j] for t in 1:4, j in 1:nyr, i in 1:nxr if cnt[t][i, j] > 0]
                isempty(pts) || (tree = KDTree(J.NU[:, unique(pts)]))
            end
            freelist = findall(p.free)
            n = length(freelist)
            fill!(idmap, 0)
            for (m, I) in enumerate(freelist)
                idmap[I] = m
            end
            s, t_ = n + 1, n + 2
            g = FlowGraph(n + 2)
            uA = [max(0.0, p.F[I]) * J.area for I in freelist]
            uB = [max(0.0, -p.F[I]) * J.area for I in freelist]
            for t in 1:4, j in 1:nyr, i in 1:nxr
                u = idmap[i, j]
                i2, j2 = _other(i, j, t, nxr, nyr)
                i2 == 0 && continue
                v = idmap[i2, j2]
                (u == 0 && v == 0) && continue
                drawn = p.mask[i, j] && p.mask[i2, j2]
                shared = drawn && cnt[t][i, j] > 0
                c = shared ? 0.0 : λ * J.W[j, t]
                if drawn && !shared && tree !== nothing
                    d = _arc_km(nn(tree, view(J.NU, :, LI[i, j]))[2])
                    c *= 1 - ρ * exp(-d^2 / (2pullr^2))
                end
                c += μ * J.W[j, t]  # every split pays for its own border too
                c == 0 && continue
                if u > 0 && v > 0
                    _add_edge!(g, u, v, c, c)
                elseif u > 0
                    lab[i2, j2] ? (uB[u] += c) : (uA[u] += c)
                else
                    lab[i, j] ? (uB[v] += c) : (uA[v] += c)
                end
            end
            for m in 1:n
                mn = min(uA[m], uB[m])
                uB[m] > mn && _add_edge!(g, s, m, uB[m] - mn, 0.0)
                uA[m] > mn && _add_edge!(g, m, t_, uA[m] - mn, 0.0)
            end
            side = _min_cut!(g, s, t_)
            for (m, I) in enumerate(freelist)
                side[m] != lab[I] && (changed += 1)
                lab[I] = side[m]
            end
            _add_counts!(cnt, p, lab, 1)
        end
        @printf("  sweep %d (pull %.2f): %d nodes changed\n", sweep, ρ, changed)
        ρ == 0 && changed == 0 && break
    end
    return labs
end

sosign_stats(J, L) = border_support_stats(border_support(J, L)...)
