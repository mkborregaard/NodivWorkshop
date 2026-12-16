# PROTOTYPE: consensus border lines found jointly for many splits.
#
# Each split gives every raster node a side (A or B). The energy is
#   sum over splits of the cost of each node's side    (max(0, d_A - d_B) * area for A,
#                                                        max(0, d_B - d_A) * area for B)
#   + λ * the length of the union of all borders        (a stretch counts once, however
#                                                        many splits have their border there)
# Nodes in resolved cells keep their side (unless within `fixtol` cells of the other side).
# Where the split's line is not drawn (the `keep` rules of `border_lines`) its border costs
# its own length, with no sharing. With λ = 0 the borders are the d_A = d_B lines of `border_lines`.
# Two parallel lines δ apart merge when δ < sqrt(2λ).
#
# Solved by block coordinate descent: one split at a time, with the others held fixed, is
# an exact binary min-cut (Dinic max-flow).

const OFFS = ((1, 0), (0, 1), (1, 1), (-1, 1))

# Cauchy-Crofton weights of the 8-neighbour edges on the raster (rows `ys`, steps hx, hy),
# in true km, so a cut's cost is the length of the border; the projection is equal-area,
# so the true km per x unit is the reciprocal of the true km per y unit
function _edge_weights(proj, ys, hx, hy)
    R = EARTH_RADIUS_KM
    W = zeros(length(ys), 4)
    for j in eachindex(ys), (t, (_, b)) in enumerate(OFFS)
        y = b == 0 ? ys[j] : (ys[j] + ys[min(j + 1, end)]) / 2
        cφ = sqrt(1 - clamp((y - proj.c) / proj.d, -1, 1)^2)
        X = hx * (π / 180) * R * cφ / proj.b
        Y = hy * R / (proj.d * cφ)
        θd = atan(Y, X)
        W[j, t] = t == 1 ? Y * θd / 2 : t == 2 ? X * (π / 2 - θd) / 2 : X * Y * π / (8 * hypot(X, Y))
    end
    area = hx * hy * (π / 180) * R^2 / (proj.b * proj.d)
    return W, area
end

"""
    joint_problem(splits, assemblage; ...)

`splits` is a vector of `(; cons, k, name)`. Sets up the raster, and per split the
smoothed field F = d_A - d_B, the nodes fixed to a side, the band of free nodes
(|F| <= band km) and the mask of nodes where the line would be drawn.
"""
function joint_problem(
    splits,
    assemblage;
    smooth=2,
    minpiece=10,
    maxdetour=1.15,
    maxland=2000,
    maxgap=Inf,
    refine=2,
    band=600.0,
    fixtol=1.5,
)
    coords = coordinates(assemblage)
    ix, iy, dx, dy = grid_index(coords)
    nx = maximum(ix)
    proj = grid_projection(assemblage)
    xlo, ylo = minimum(coords[:, 1]) - dx / 2, minimum(coords[:, 2]) - dy / 2
    xhi = xlo + nx * dx
    cellpos = Dict((ix[i], iy[i]) => i for i in axes(coords, 1))
    cell_at(x, y) = get(
        cellpos,
        (mod1(floor(Int, (x - xlo) / dx) + 1, nx), floor(Int, (y - ylo) / dy) + 1),
        0,
    )
    U = reduce(hcat, (_unitvec(proj, coords[i, 1], coords[i, 2]) for i in axes(coords, 1)))
    hx, hy = dx / refine, dy / refine
    xs = [xlo + (k - 0.5) * hx for k in 1:(nx * refine)]
    ybot = max(ylo - 5dy, proj.c - proj.d * sind(88))
    ytop = min(ylo + maximum(iy) * dy + 5dy, proj.c + proj.d * sind(88))
    ys = collect(ybot:hy:ytop)
    nodes = [_unitvec(proj, x, y) for x in xs, y in ys]
    nodecell = [cell_at(x, y) for x in xs, y in ys]
    W, area = _edge_weights(proj, ys, hx, hy)
    step = dx / 4
    slack = (smooth + 1) * dx / EARTH_RADIUS_KM

    probs = map(splits) do s
        cons, k = s.cons, s.k
        A, B = split_sides(view(cons.split, :, k), ix, iy, nx; minpiece)
        treeA, treeB = KDTree(U[:, A]), KDTree(U[:, B])
        dA = map(p -> _arc_km(nn(treeA, p)[2]), nodes)
        dB = map(p -> _arc_km(nn(treeB, p)[2]), nodes)
        F = _gauss_blur(dA .- dB, smooth * refine)
        sA, sB = Set(A), Set(B)
        fixed = zeros(Int8, size(F))
        for I in eachindex(F)
            c = nodecell[I]
            c in sA && dB[I] > fixtol * dx && (fixed[I] = 1)
            c in sB && dA[I] > fixtol * dx && (fixed[I] = -1)
        end
        function uncovered_land(p, q)
            θ = acos(clamp(p' * q, -1, 1))
            θ < 1e-9 && return 0.0
            n = max(1, ceil(Int, θ * EARTH_RADIUS_KM / step))
            c = 0
            for t in ((1:n) .- 0.5) ./ n
                v = (sin((1 - t) * θ) .* p .+ sin(t * θ) .* q) ./ sin(θ)
                i = cell_at(_project(proj, v)...)
                i > 0 && cons.coverage[i, k] < cons.minmembers && (c += 1)
            end
            return c * θ * EARTH_RADIUS_KM / n
        end
        function keep(pt)
            p = _unitvec(proj, pt[1], pt[2])
            ia, _ = nn(treeA, p)
            ib, _ = nn(treeB, p)
            a, b = U[:, A[ia]], U[:, B[ib]]
            da, db = acos(clamp(a' * p, -1, 1)), acos(clamp(b' * p, -1, 1))
            (da + db) * EARTH_RADIUS_KM <= maxgap || return false
            between = da + db <= maxdetour * acos(clamp(a' * b, -1, 1)) + slack
            return between && uncovered_land(p, a) + uncovered_land(p, b) <= maxland
        end
        inband = abs.(F) .<= band
        mask = falses(size(F))
        for I in findall(inband)
            mask[I] = keep((xs[I[1]], ys[I[2]]))
        end
        free = inband .& (fixed .== 0)
        return (; name=s.name, F, fixed, free, mask, keep)
    end
    water = nodecell .== 0
    NU = reduce(hcat, vec(nodes))
    return (; xs, ys, xlo, xhi, dx, hx, hy, W, area, probs, proj, smooth, refine, water, NU)
end

### ---- Max-flow (Dinic) ---- ###

struct FlowGraph
    head::Vector{Int}
    nxt::Vector{Int}
    to::Vector{Int}
    cap::Vector{Float64}
end
FlowGraph(n) = FlowGraph(zeros(Int, n), Int[], Int[], Float64[])
function add_edge!(g, u, v, c, crev)
    push!(g.to, v), push!(g.cap, c), push!(g.nxt, g.head[u])
    g.head[u] = length(g.to)
    push!(g.to, u), push!(g.cap, crev), push!(g.nxt, g.head[v])
    g.head[v] = length(g.to)
    return nothing
end
_rev(e) = isodd(e) ? e + 1 : e - 1

# Max flow from s to t; returns the nodes on the source side of the min cut
function min_cut!(g, s, t; eps=1e-7)
    n = length(g.head)
    level = zeros(Int, n)
    it = zeros(Int, n)
    q = Int[]
    path = Int[]
    while true
        fill!(level, -1)
        level[s] = 0
        empty!(q)
        push!(q, s)
        qi = 1
        while qi <= length(q)
            u = q[qi]
            qi += 1
            e = g.head[u]
            while e != 0
                v = g.to[e]
                if g.cap[e] > eps && level[v] < 0
                    level[v] = level[u] + 1
                    push!(q, v)
                end
                e = g.nxt[e]
            end
        end
        level[t] < 0 && break
        copyto!(it, g.head)
        while true
            empty!(path)
            u = s
            found = false
            while true
                if u == t
                    found = true
                    break
                end
                e = it[u]
                while e != 0 && !(g.cap[e] > eps && level[g.to[e]] == level[u] + 1)
                    e = g.nxt[e]
                end
                it[u] = e
                if e == 0
                    level[u] = -1
                    isempty(path) && break
                    e2 = pop!(path)
                    u = g.to[_rev(e2)]
                    it[u] = g.nxt[it[u]]
                else
                    push!(path, e)
                    u = g.to[e]
                end
            end
            found || break
            b = minimum(g.cap[e] for e in path)
            for e in path
                g.cap[e] -= b
                g.cap[_rev(e)] += b
            end
        end
    end
    # source side: reachable in the residual graph
    side = falses(n)
    side[s] = true
    empty!(q)
    push!(q, s)
    qi = 1
    while qi <= length(q)
        u = q[qi]
        qi += 1
        e = g.head[u]
        while e != 0
            v = g.to[e]
            if g.cap[e] > eps && !side[v]
                side[v] = true
                push!(q, v)
            end
            e = g.nxt[e]
        end
    end
    return side
end

### ---- Joint solve ---- ###

# Is the edge of type t from node (i, j) inside the raster, and its other end
_other(i, j, t, nxr, nyr) =
    (j2 = j + OFFS[t][2]; j2 <= nyr ? (mod1(i + OFFS[t][1], nxr), j2) : (0, 0))

_counts_cut(p, lab, i, j, i2, j2) = p.mask[i, j] && p.mask[i2, j2] && lab[i, j] != lab[i2, j2]

function _add_counts!(cnt, p, lab, sgn)
    nxr, nyr = size(lab)
    for t in 1:4, j in 1:nyr, i in 1:nxr
        i2, j2 = _other(i, j, t, nxr, nyr)
        i2 == 0 && continue
        _counts_cut(p, lab, i, j, i2, j2) && (cnt[t][i, j] += sgn)
    end
    return cnt
end

# λ of the edge from (i, j) to (i2, j2): λwater where both ends are over water
_lam(J, λ, λwater, i, j, i2, j2) = J.water[i, j] && J.water[i2, j2] ? λwater : λ

function joint_energy(J, labs, cnt, λ, λwater=λ; uwater=1.0)
    E = 0.0
    for (p, lab) in zip(J.probs, labs), I in eachindex(lab)
        E += (lab[I] ? max(0.0, p.F[I]) : max(0.0, -p.F[I])) * J.area * (J.water[I] ? uwater : 1.0)
    end
    unary = E
    nxr, nyr = size(cnt[1])
    for (p, lab) in zip(J.probs, labs), t in 1:4, j in 1:nyr, i in 1:nxr  # undrawn borders
        i2, j2 = _other(i, j, t, nxr, nyr)
        (i2 == 0 || lab[i, j] == lab[i2, j2] || (p.mask[i, j] && p.mask[i2, j2])) && continue
        E += _lam(J, λ, λwater, i, j, i2, j2) * J.W[j, t]
    end
    for t in 1:4, j in 1:nyr, i in 1:nxr
        cnt[t][i, j] > 0 || continue
        i2, j2 = _other(i, j, t, nxr, nyr)
        E += _lam(J, λ, λwater, i, j, i2, j2) * J.W[j, t]
    end
    return E, unary
end

"""
    joint_solve(J, λ; λwater=λ, anneal=(), maxsweeps=15) -> labels

Labels (true = side A) per split minimising the joint energy, by min-cuts of one split at
a time, starting from the λ = 0 solution. Over water the length of a border costs `λwater`.

`anneal` is a falling sequence of pull strengths ρ (e.g. (0.8, 0.5, 0.25)), one sweep each,
before the exact sweeps: in those, a stretch of border near another split's border is
already cheaper, by the factor 1 - ρ exp(-d²/2r²) at distance d, with r half the merge
distance there. Two lines then move towards each other step by step and can meet halfway;
moving one split at a time on the exact energy, one line has to jump all the way onto the
other.
"""
function joint_solve(J, λ; λwater=λ, uwater=1.0, anneal=(), maxsweeps=15, verbose=true)
    nxr, nyr = size(J.probs[1].F)
    labs = [(p.fixed .== 1) .| ((p.fixed .== 0) .& (p.F .< 0)) for p in J.probs]
    cnt = [zeros(Int, nxr, nyr) for _ in 1:4]
    for (p, lab) in zip(J.probs, labs)
        _add_counts!(cnt, p, lab, 1)
    end
    λ == 0 && λwater == 0 && return labs
    verbose && @printf("  start: E = %.4g\n", joint_energy(J, labs, cnt, λ, λwater; uwater)[1])
    idmap = zeros(Int, nxr, nyr)
    LI = LinearIndices((nxr, nyr))
    schedule = [collect(Float64, anneal); zeros(maxsweeps)]
    for (sweep, ρ) in enumerate(schedule)
        changed = 0
        for (k, p) in enumerate(J.probs)
            lab = labs[k]
            _add_counts!(cnt, p, lab, -1)
            tree = nothing
            if ρ > 0  # the other splits' borders, for the pull
                pts = [LI[i, j] for t in 1:4, j in 1:nyr, i in 1:nxr if cnt[t][i, j] > 0]
                isempty(pts) || (tree = KDTree(J.NU[:, unique(pts)]))
            end
            freelist = findall(p.free)
            n = length(freelist)
            fill!(idmap, 0)
            for (m, I) in enumerate(freelist)
                idmap[I] = m
            end
            s, tt = n + 1, n + 2
            g = FlowGraph(n + 2)
            uw(I) = J.water[I] ? uwater : 1.0
            uA = [max(0.0, p.F[I]) * J.area * uw(I) for I in freelist]
            uB = [max(0.0, -p.F[I]) * J.area * uw(I) for I in freelist]
            for t in 1:4, j in 1:nyr, i in 1:nxr
                u = idmap[i, j]
                i2, j2 = _other(i, j, t, nxr, nyr)
                i2 == 0 && continue
                v = idmap[i2, j2]
                (u == 0 && v == 0) && continue
                drawn = p.mask[i, j] && p.mask[i2, j2]
                drawn && cnt[t][i, j] > 0 && continue  # another split pays for this stretch
                lam = _lam(J, λ, λwater, i, j, i2, j2)
                c = lam * J.W[j, t]
                if drawn && tree !== nothing
                    r = sqrt(2lam / (J.water[i, j] ? uwater : 1.0)) / 2  # half the merge distance, km
                    d = _arc_km(nn(tree, view(J.NU, :, LI[i, j]))[2])
                    c *= 1 - ρ * exp(-d^2 / (2r^2))
                end
                if u > 0 && v > 0
                    add_edge!(g, u, v, c, c)
                elseif u > 0
                    lab[i2, j2] ? (uB[u] += c) : (uA[u] += c)
                else
                    lab[i, j] ? (uB[v] += c) : (uA[v] += c)
                end
            end
            for m in 1:n
                mn = min(uA[m], uB[m])
                uB[m] > mn && add_edge!(g, s, m, uB[m] - mn, 0.0)
                uA[m] > mn && add_edge!(g, m, tt, uA[m] - mn, 0.0)
            end
            side = min_cut!(g, s, tt)
            for (m, I) in enumerate(freelist)
                side[m] != lab[I] && (changed += 1)
                lab[I] = side[m]
            end
            _add_counts!(cnt, p, lab, 1)
        end
        E, Eu = joint_energy(J, labs, cnt, λ, λwater; uwater)
        verbose && @printf("  sweep %d (pull %.2f): %d nodes changed, E = %.4g (unary %.4g)\n", sweep, ρ, changed, E, Eu)
        ρ == 0 && changed == 0 && break
    end
    return labs
end

"""
    joint_lines(J, labs; sigma=2, minlength=5, passes=3)

The border lines of each split's labels: the zero contour of the ±1 labels blurred by
`sigma` raster steps, kept where the split's `keep` rule holds, bridged, smoothed and cut
at the map edges as in `border_lines`.
"""
function joint_lines(J, labs; sigma=2, minlength=5, passes=3)
    xs, ys, hx = J.xs, J.ys, J.hx
    pad = ceil(Int, 3 * sigma) + 2
    xpad = [xs[1] .- (pad:-1:1) .* hx; xs; xs[end] .+ (1:pad) .* hx]
    wrapcols = [mod1(k - pad, length(xs)) for k in eachindex(xpad)]
    minlen = minlength * J.dx
    return map(zip(J.probs, labs)) do (p, lab)
        G = _gauss_blur(ifelse.(lab, -1.0, 1.0), sigma)
        Gpad = G[wrapcols, :]
        lines = Vector{Point2f}[]
        for line in Contour.lines(Contour.contour(xpad, ys, Gpad, 0.0))
            cx, cy = Contour.coordinates(line)
            pts = Point2f.(cx, cy)
            flags = _bridge(p.keep.(pts), pts, minlen)
            closed = all(flags) && length(pts) > 2 && pts[1] ≈ pts[end]
            runs = Vector{Point2f}[]
            cur = Point2f[]
            for (pt, f) in zip(pts, flags)
                if f
                    push!(cur, pt)
                else
                    length(cur) > 1 && push!(runs, cur)
                    cur = Point2f[]
                end
            end
            length(cur) > 1 && push!(runs, cur)
            for run in runs
                _line_length(run) >= minlen || continue
                append!(lines, _clip_x(_chaikin(run, passes; closed), J.xlo, J.xhi))
            end
        end
        filter(l -> _line_length(l) > 0, lines)
    end
end

### ---- Support of each stretch, and the consensus map ---- ###

# Unit vectors of the segment midpoints of each split's lines, with segment ids
function _segments(J, lines)
    map(lines) do ls
        segs = [(l, q) for l in eachindex(ls) for q in 2:length(ls[l])]
        mids = [(ls[l][q - 1] + ls[l][q]) / 2 for (l, q) in segs]
        lens = [
            acos(clamp(_unitvec(J.proj, ls[l][q - 1]...)' * _unitvec(J.proj, ls[l][q]...), -1, 1)) * EARTH_RADIUS_KM
            for (l, q) in segs
        ]
        U = isempty(mids) ? zeros(3, 0) : reduce(hcat, [_unitvec(J.proj, m...) for m in mids])
        (; segs, U, lens)
    end
end

"""
    line_support(J, lines; within=40) -> (support, first)

For every segment of every split's lines: which splits (itself included) have a line
within `within` km (`support`, a vector of split indices), and whether it is the
first split in the list to be there (`first`, so a shared stretch is drawn once).
"""
function line_support(J, lines; within=40)
    S = _segments(J, lines)
    trees = [size(s.U, 2) > 0 ? KDTree(s.U) : nothing for s in S]
    r = 2 * sin(within / 2 / EARTH_RADIUS_KM)
    support = [Vector{Vector{Int}}(undef, length(s.segs)) for s in S]
    first = [falses(length(s.segs)) for s in S]
    for (k, s) in enumerate(S), q in eachindex(s.segs)
        v = s.U[:, q]
        sup = [j for j in eachindex(S) if j == k || (trees[j] !== nothing && nn(trees[j], v)[2] <= r)]
        support[k][q] = sup
        first[k][q] = minimum(sup) == k
    end
    return support, first, S
end

"""
    consensus_map(J, lines, assemblage; within=40, title="", widths=(1.0, 2.5, 4.0, 5.5))

Every stretch of border drawn once, with its width set by the number of splits that have
their border there (1, 2, 3, 4 or more).
"""
function consensus_map(J, lines, assemblage; within=40, title="", widths=(1.0, 2.5, 4.0, 5.5), size=(1800, 900), background=ax -> draw_land!(ax, assemblage), cols=(RGBf(0.55, 0.55, 0.6), RGBf(0.15, 0.3, 0.6), RGBf(0.1, 0.15, 0.45), RGBf(0.05, 0.05, 0.2)))
    support, first, S = line_support(J, lines; within)
    fig = Figure(; size)
    ax = Axis(fig[1, 1]; title, aspect=DataAspect())
    hidedecorations!(ax)
    background(ax)
    pieces = [Tuple{Int,Vector{Point2f}}[] for _ in 1:4]
    for (k, ls) in enumerate(lines)
        s = S[k]
        cur, curw, curl = Point2f[], 0, 0
        for (q, (l, i)) in enumerate(s.segs)
            w = first[k][q] ? min(length(support[k][q]), 4) : 0
            if w != curw || l != curl
                curw > 0 && length(cur) > 1 && push!(pieces[curw], (k, cur))
                cur = w > 0 ? [ls[l][i - 1]] : Point2f[]
            end
            w > 0 && push!(cur, ls[l][i])
            curw, curl = w, l
        end
        curw > 0 && length(cur) > 1 && push!(pieces[curw], (k, cur))
    end
    for w in 1:4, (_, pc) in pieces[w]
        lines!(ax, pc; color=:white, linewidth=widths[w] + 2)
    end
    for w in 1:4, (_, pc) in pieces[w]
        lines!(ax, pc; color=cols[w], linewidth=widths[w])
    end
    border_limits!(ax, assemblage)
    Legend(
        fig[2, 1],
        [LineElement(; color=cols[w], linewidth=widths[w]) for w in 1:4],
        ["1 split", "2 splits", "3 splits", "4 or more"];
        orientation=:horizontal,
        framevisible=false,
    )
    return fig, support, first, S
end

# Share of the total drawn length (counted per split) that is shared with another split,
# and the length of the union (each shared stretch once)
function support_stats(support, first, S)
    tot = sum(sum(s.lens) for s in S)
    shared = sum(sum(s.lens[q] for q in eachindex(s.segs) if length(support[k][q]) > 1; init=0.0) for (k, s) in enumerate(S))
    union = sum(sum(s.lens[q] for q in eachindex(s.segs) if first[k][q]; init=0.0) for (k, s) in enumerate(S))
    return (; tot, shared=shared / tot, union)
end
