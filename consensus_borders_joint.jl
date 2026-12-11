# EXPLORATORY: consensus border lines, found jointly for many splits. Builds on
# consensus_borders_functions.jl (include that first). See "Consensus border lines found
# jointly" in docs/sos_pattern_grouping_design.md. The script is consensus_borders.jl.
#
# Each split gives every node of a raster a side, A or B. The energy is
#   the sum over splits of the cost of each node's side: |d_A - d_B| * area for a node on
#       the wrong side of the split's own midline (d_A, d_B: smoothed distances to the
#       nearest A and B cell, as in `border_lines`), weighted down over open water;
#   + λ * the length of the union of all drawn borders: a stretch shared by several splits
#       is paid once. Where a split's line is not drawn (the rules of `border_lines`) its
#       border costs its own length, with no sharing.
# Nodes in resolved cells keep their side, unless they are close to the other side. Two
# parallel lines δ apart merge when δ < sqrt(2λ / w), w the weight of the side costs there,
# so λ and w are set from merge distances in km. With no merging the borders are the lines
# of `border_lines`.
#
# Solved by block coordinate descent: for one split at a time, with the others held fixed,
# the best labels are an exact binary min-cut (Dinic max-flow).

using Printf: @printf

const OFFSETS = ((1, 0), (0, 1), (1, 1), (-1, 1))

# Cauchy-Crofton weights of the 8-neighbour edges on the raster (rows `ys`, steps hx, hy),
# in true km, so the cost of a cut is the length of the border. The grid is equal-area, so
# the true km per x unit is the reciprocal of the true km per y unit. Also the true area of
# a node.
function _edge_weights(proj, ys, hx, hy)
    R = EARTH_RADIUS_KM
    W = zeros(length(ys), 4)
    for j in eachindex(ys), (t, (_, b)) in enumerate(OFFSETS)
        y = b == 0 ? ys[j] : (ys[j] + ys[min(j + 1, end)]) / 2
        cφ = sqrt(1 - clamp((y - proj.c) / proj.d, -1, 1)^2)
        X = hx * (π / 180) * R * cφ / proj.b
        Y = hy * R / (proj.d * cφ)
        θ = atan(Y, X)
        W[j, t] = if t == 1
            Y * θ / 2
        elseif t == 2
            X * (π / 2 - θ) / 2
        else
            X * Y * π / (8 * hypot(X, Y))
        end
    end
    area = hx * hy * (π / 180) * R^2 / (proj.b * proj.d)
    return W, area
end

"""
    joint_border_problem(splits, assemblage; smooth=2, minpiece=10, maxdetour=1.15,
                         maxland=2000, maxgap=Inf, maxwater=Inf, refine=2, band=1500.0,
                         bandwater=band, fixtol=1.5, landsigma=1.5, hmin=0.5)

Sets up the joint problem. `splits` is a vector of `(; cons, k, name)`: split `k` of the
consensus `cons` (from `sos_consensus`), with a label. The raster has `refine` nodes per
grid cell. Per split it holds the smoothed field F = d_A - d_B (km), the nodes fixed to a
side (those in resolved cells, unless within `fixtol` cells of the other side), the free
nodes (the others with |F| ≤ `band` km, easing to `bandwater` km in open water) and the
nodes where the line would be drawn. A line can move at most about `band` / 2 km off its
midline. A wider band at sea (4000 km) changed little in the Pacific and took 2-3 times as
long, so it is off by default.
`smooth`, `minpiece`, `maxdetour`, `maxland`, `maxgap` and `maxwater` are as in
`border_lines`.

The side costs are weighted down over open water (see `joint_border_labels`). The weight
eases from land out to sea: it follows the land mask blurred by `landsigma` cells, so a
coast is no step in the cost, and an island of a few cells counts as sea.

Per split it also holds h, the half-width of the band between the two sides at each node:
(d_A + d_B) / 2, smoothed as F, and at least `hmin` cells (the grid's own resolution).
This is the scale on which the split leaves the place of its border open, used by
`joint_border_labels` with `merge`.
"""
function joint_border_problem(
    splits,
    assemblage;
    smooth=2,
    minpiece=10,
    maxdetour=1.15,
    maxland=2000,
    maxgap=Inf,
    maxwater=Inf,
    refine=2,
    band=1500.0,
    bandwater=band,
    fixtol=1.5,
    landsigma=1.5,
    hmin=0.5,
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
    nodecell = [cell_at(x, y) for x in xs, y in ys]
    W, area = _edge_weights(proj, ys, hx, hy)
    step = dx / 4
    slack = (smooth + 1) * dx / EARTH_RADIUS_KM

    land = _gauss_blur(Float64.(nodecell .> 0), landsigma * refine)
    wl = clamp.(2 .* land, 0, 1)
    nodeband = wl .* band .+ (1 .- wl) .* bandwater

    probs = map(splits) do s
        cons, k = s.cons, s.k
        A, B = split_sides(view(cons.split, :, k), ix, iy, nx; minpiece)
        treeA, treeB = KDTree(U[:, A]), KDTree(U[:, B])
        dA = map(p -> _arc_km(nn(treeA, p)[2]), nodes)
        dB = map(p -> _arc_km(nn(treeB, p)[2]), nodes)
        F = _gauss_blur(dA .- dB, smooth * refine)
        # half-width of the unresolved band (or sea gap) between the sides: between two
        # sides a strip of width 2h apart, d_A + d_B = 2h
        h = Float32.(max.(_gauss_blur((dA .+ dB) ./ 2, smooth * refine), hmin * dx))
        sA, sB = Set(A), Set(B)
        fixed = zeros(Int8, size(F))
        for I in eachindex(F)
            c = nodecell[I]
            c in sA && dB[I] > fixtol * dx && (fixed[I] = 1)
            c in sB && dA[I] > fixtol * dx && (fixed[I] = -1)
        end
        # km of land the split doesn't cover, and km of sea, on the great circle from p to q
        function path_km(p, q)
            θ = acos(clamp(p' * q, -1, 1))
            θ < 1e-9 && return 0.0, 0.0
            n = max(1, ceil(Int, θ * EARTH_RADIUS_KM / step))
            c, w = 0, 0
            for t in ((1:n) .- 0.5) ./ n
                v = (sin((1 - t) * θ) .* p .+ sin(t * θ) .* q) ./ sin(θ)
                i = cell_at(_project(proj, v)...)
                i == 0 && (w += 1)
                i > 0 && cons.coverage[i, k] < cons.minmembers && (c += 1)
            end
            return (c, w) .* (θ * EARTH_RADIUS_KM / n)
        end
        # the rules of `border_lines` for where a line is drawn
        function keep(pt)
            p = _unitvec(proj, pt[1], pt[2])
            ia, _ = nn(treeA, p)
            ib, _ = nn(treeB, p)
            a, b = U[:, A[ia]], U[:, B[ib]]
            da, db = acos(clamp(a' * p, -1, 1)), acos(clamp(b' * p, -1, 1))
            (da + db) * EARTH_RADIUS_KM <= maxgap || return false
            between = da + db <= maxdetour * acos(clamp(a' * b, -1, 1)) + slack
            between || return false
            (la, wa), (lb, wb) = path_km(p, a), path_km(p, b)
            return la + lb <= maxland && wa + wb <= maxwater
        end
        inband = abs.(F) .<= nodeband
        mask = falses(size(F))
        for I in findall(inband)
            mask[I] = keep((xs[I[1]], ys[I[2]]))
        end
        free = inband .& (fixed .== 0)
        return (;
            name=s.name, F, h, nmembers=length(cons.members[k]), fixed, free, mask, keep
        )
    end
    NU = reduce(hcat, vec(nodes))
    return (; xs, ys, xlo, xhi, dx, hx, hy, W, area, probs, proj, refine, land, NU)
end

### ---- Max-flow (Dinic) ---- ###

struct FlowGraph
    head::Vector{Int}
    nxt::Vector{Int}
    to::Vector{Int}
    cap::Vector{Float64}
end
FlowGraph(n) = FlowGraph(zeros(Int, n), Int[], Int[], Float64[])

function _add_edge!(g, u, v, c, crev)
    push!(g.to, v), push!(g.cap, c), push!(g.nxt, g.head[u])
    g.head[u] = length(g.to)
    push!(g.to, u), push!(g.cap, crev), push!(g.nxt, g.head[v])
    g.head[v] = length(g.to)
    return nothing
end
_rev(e) = isodd(e) ? e + 1 : e - 1

# Nodes reachable from s in the residual graph
function _reachable(g, s, eps)
    side = falses(length(g.head))
    side[s] = true
    q = [s]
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

# Max flow from s to t; returns the nodes on the source side of the min cut
function _min_cut!(g, s, t; eps=1e-7)
    n = length(g.head)
    level = zeros(Int, n)
    it = zeros(Int, n)
    q = Int[]
    path = Int[]
    while true
        # breadth-first levels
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
        # augmenting paths along the levels (iterative depth-first search)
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
    return _reachable(g, s, eps)
end

### ---- Joint labels ---- ###

# The other end of the edge of type t from node (i, j), or (0, 0) off the raster
function _other(i, j, t, nxr, nyr)
    j2 = j + OFFSETS[t][2]
    return j2 <= nyr ? (mod1(i + OFFSETS[t][1], nxr), j2) : (0, 0)
end

function _drawn_cut(p, lab, i, j, i2, j2)
    return p.mask[i, j] && p.mask[i2, j2] && lab[i, j] != lab[i2, j2]
end

# Add sgn to the count of drawn cuts on each edge for one split's labels
function _add_counts!(cnt, p, lab, sgn)
    nxr, nyr = size(lab)
    for t in 1:4, j in 1:nyr, i in 1:nxr
        i2, j2 = _other(i, j, t, nxr, nyr)
        i2 == 0 && continue
        _drawn_cut(p, lab, i, j, i2, j2) && (cnt[t][i, j] += sgn)
    end
    return cnt
end

# Weight of the side costs at node I: 1 on and near land, `uwater` in open water
_side_weight(J, I, uwater) = uwater + (1 - uwater) * clamp(2 * J.land[I], 0, 1)

# The weight of the side costs of split p at node I, w(p, I)
function _weight_function(J, merge, merge_land, merge_water, members)
    if merge === nothing
        uwater = (merge_land / merge_water)^2
        return merge_land^2 / 2, (p, I) -> _side_weight(J, I, uwater)
    end
    nbar = members ? sum(p -> p.nmembers, J.probs) / length(J.probs) : 1.0
    return merge^2 / 2, (p, I) -> (members ? p.nmembers / nbar : 1.0) / Float64(p.h[I])^2
end

"""
    joint_border_energy(J, labs, cnt, λ, weight) -> (energy, side costs)

`weight(p, I)` is the weight of the side cost of split `p` at node `I`.
"""
function joint_border_energy(J, labs, cnt, λ, weight)
    E = 0.0
    for (p, lab) in zip(J.probs, labs), I in eachindex(lab)
        wrong = lab[I] ? max(0.0, p.F[I]) : max(0.0, -p.F[I])
        E += wrong * J.area * weight(p, I)
    end
    side = E
    nxr, nyr = size(cnt[1])
    for (p, lab) in zip(J.probs, labs), t in 1:4, j in 1:nyr, i in 1:nxr  # undrawn borders
        i2, j2 = _other(i, j, t, nxr, nyr)
        (i2 == 0 || lab[i, j] == lab[i2, j2] || (p.mask[i, j] && p.mask[i2, j2])) &&
            continue
        E += λ * J.W[j, t]
    end
    for t in 1:4, j in 1:nyr, i in 1:nxr  # drawn borders, each edge once
        cnt[t][i, j] > 0 && (E += λ * J.W[j, t])
    end
    return E, side
end

"""
    joint_border_labels(J; merge_land=250, merge_water=2000, merge=nothing, members=false,
                        pull=(0.8, 0.6, 0.4, 0.2), maxsweeps=15, verbose=false)

The side (true = A) of every raster node for every split of the problem `J`, minimising
the joint energy. Two lines merge when they are closer than `merge_land` km on land, and
`merge_water` km in open water: λ = merge_land² / 2, and the side costs over open water
are weighted by (merge_land / merge_water)².

With `merge` (unitless) the merge distance is set by the data instead: the side costs of a
split are weighted by 1 / h², h the half-width of its unresolved band there (see
`joint_border_problem`), and λ = merge² / 2. A line then moves off its midline in units of
its own uncertainty, and two lines merge when they are within about `merge` half-widths of
each other, on land and at sea alike. With `members`, the weight is also multiplied by the
number of members of the split's cluster over the mean number: the consensus of n nodes
places a border to about h / √n, though nested nodes are not independent.

Starts from the unmerged borders and moves one split at a time by an exact min-cut, with
the others held fixed. In the first sweeps, one per value of `pull`, a stretch of border
near another split's border is already cheaper, by the factor 1 - ρ exp(-d²/2r²) at
distance d, with r half the merge distance there. Two lines then move towards each other
step by step and meet halfway; on the exact energy alone, one line would have to jump all
the way onto the other. Exact sweeps follow, until no node changes side.
"""
function joint_border_labels(
    J;
    merge_land=250,
    merge_water=2000,
    merge=nothing,
    members=false,
    pull=(0.8, 0.6, 0.4, 0.2),
    maxsweeps=15,
    verbose=false,
)
    λ, weight = _weight_function(J, merge, merge_land, merge_water, members)
    nxr, nyr = size(J.probs[1].F)
    labs = [(p.fixed .== 1) .| ((p.fixed .== 0) .& (p.F .< 0)) for p in J.probs]
    cnt = [zeros(Int, nxr, nyr) for _ in 1:4]
    for (p, lab) in zip(J.probs, labs)
        _add_counts!(cnt, p, lab, 1)
    end
    λ == 0 && return labs
    idmap = zeros(Int, nxr, nyr)
    LI = LinearIndices((nxr, nyr))
    for (sweep, ρ) in enumerate([collect(Float64, pull); zeros(maxsweeps)])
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
            s, t_ = n + 1, n + 2
            g = FlowGraph(n + 2)
            w = [weight(p, I) * J.area for I in freelist]
            uA = [max(0.0, p.F[I]) for I in freelist] .* w
            uB = [max(0.0, -p.F[I]) for I in freelist] .* w
            for t in 1:4, j in 1:nyr, i in 1:nxr
                u = idmap[i, j]
                i2, j2 = _other(i, j, t, nxr, nyr)
                i2 == 0 && continue
                v = idmap[i2, j2]
                (u == 0 && v == 0) && continue
                drawn = p.mask[i, j] && p.mask[i2, j2]
                drawn && cnt[t][i, j] > 0 && continue  # another split pays for this stretch
                c = λ * J.W[j, t]
                if drawn && tree !== nothing
                    r = sqrt(2λ / weight(p, LI[i, j])) / 2
                    d = _arc_km(nn(tree, view(J.NU, :, LI[i, j]))[2])
                    c *= 1 - ρ * exp(-d^2 / (2r^2))
                end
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
        if verbose
            E, Es = joint_border_energy(J, labs, cnt, λ, weight)
            @printf(
                "sweep %d (pull %.2f): %d nodes changed, E = %.4g (sides %.4g)\n",
                sweep,
                ρ,
                changed,
                E,
                Es
            )
        end
        ρ == 0 && changed == 0 && break
    end
    return labs
end

"""
    joint_border_lines(J, labs; sigma=2, sigmawater=4, minlength=5, passes=3)

The border lines of each split's labels: the zero contour of the ±1 labels blurred by
`sigma` raster steps near land and `sigmawater` in open water, where the place of a line
is poorly known. Kept where the rules of `border_lines` hold, bridged, smoothed by
`passes` of Chaikin corner cutting and cut at the map edges, as in `border_lines`.
"""
function joint_border_lines(J, labs; sigma=2, sigmawater=4, minlength=5, passes=3)
    xs, ys, hx = J.xs, J.ys, J.hx
    pad = ceil(Int, 3 * max(sigma, sigmawater)) + 2
    xpad = [xs[1] .- (pad:-1:1) .* hx; xs; xs[end] .+ (1:pad) .* hx]
    wrapcols = [mod1(k - pad, length(xs)) for k in eachindex(xpad)]
    minlen = minlength * J.dx
    wl = clamp.(2 .* J.land, 0, 1)
    return map(zip(J.probs, labs)) do (p, lab)
        L = ifelse.(lab, -1.0, 1.0)
        G = wl .* _gauss_blur(L, sigma) .+ (1 .- wl) .* _gauss_blur(L, sigmawater)
        lines = Vector{Point2f}[]
        for line in Contour.lines(Contour.contour(xpad, ys, G[wrapcols, :], 0.0))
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
        return filter(l -> _line_length(l) > 0, lines)
    end
end

### ---- Support of each stretch, and the map ---- ###

# Segments of each split's lines: their (line, point) ids, the unit vectors of their
# midpoints and their lengths in km
function _segments(proj, lines)
    return map(lines) do ls
        segs = [(l, q) for l in eachindex(ls) for q in 2:length(ls[l])]
        mids = [(ls[l][q - 1] + ls[l][q]) / 2 for (l, q) in segs]
        lens = map(segs) do (l, q)
            a, b = _unitvec(proj, ls[l][q - 1]...), _unitvec(proj, ls[l][q]...)
            return acos(clamp(a' * b, -1, 1)) * EARTH_RADIUS_KM
        end
        U = isempty(mids) ? zeros(3, 0) : reduce(hcat, [_unitvec(proj, m...) for m in mids])
        return (; segs, U, lens)
    end
end

"""
    border_support(J, lines; within=40) -> (support, first, segments)

For every segment of every split's lines: the splits (itself included) that have a line
within `within` km (`support`), and whether it is the first of them in the list (`first`),
so a shared stretch is drawn once.
"""
function border_support(J, lines; within=40)
    S = _segments(J.proj, lines)
    trees = [size(s.U, 2) > 0 ? KDTree(s.U) : nothing for s in S]
    r = 2 * sin(within / 2 / EARTH_RADIUS_KM)
    support = [Vector{Vector{Int}}(undef, length(s.segs)) for s in S]
    first = [falses(length(s.segs)) for s in S]
    for (k, s) in enumerate(S), q in eachindex(s.segs)
        v = s.U[:, q]
        sup = [
            j for
            j in eachindex(S) if j == k || (trees[j] !== nothing && nn(trees[j], v)[2] <= r)
        ]
        support[k][q] = sup
        first[k][q] = minimum(sup) == k
    end
    return support, first, S
end

"""
    border_support_stats(support, first, segments) -> (; total, shared, union)

The total length of all lines (km, each split counted), the share of it that lies within
reach of another split's line, and the length with each shared stretch counted once.
"""
function border_support_stats(support, first, S)
    total = sum(sum(s.lens) for s in S)
    shared = sum(
        sum(s.lens[q] for q in eachindex(s.segs) if length(support[k][q]) > 1; init=0.0) for
        (k, s) in enumerate(S)
    )
    union = sum(
        sum(s.lens[q] for q in eachindex(s.segs) if first[k][q]; init=0.0) for
        (k, s) in enumerate(S)
    )
    return (; total, shared=shared / total, union)
end

const SUPPORT_COLORS = (
    RGBf(0.55, 0.55, 0.6),
    RGBf(0.15, 0.3, 0.6),
    RGBf(0.1, 0.15, 0.45),
    RGBf(0.05, 0.05, 0.2),
)

"""
    border_uncertain(splits, assemblage; minsea=100, minpiece=10) -> (j, v) -> Bool

Whether a point (unit vector `v`) of split `j`'s border has an uncertain place: it lies on
land the split leaves unresolved, and both the nearest A cell and the nearest B cell are
reached only across at least `minsea` km of sea. The split then says the two sides differ
but not where on that land the border runs (e.g. Borneo, between mainland Asia and
Wallacea). `splits` as in `joint_border_problem`.
"""
function border_uncertain(splits, assemblage; minsea=100, minpiece=10)
    coords = coordinates(assemblage)
    ix, iy, dx, dy = grid_index(coords)
    nx = maximum(ix)
    proj = grid_projection(assemblage)
    xlo, ylo = minimum(coords[:, 1]) - dx / 2, minimum(coords[:, 2]) - dy / 2
    cellpos = Dict((ix[i], iy[i]) => i for i in axes(coords, 1))
    function cell_at(x, y)
        key = (mod1(floor(Int, (x - xlo) / dx) + 1, nx), floor(Int, (y - ylo) / dy) + 1)
        return get(cellpos, key, 0)
    end
    U = reduce(hcat, (_unitvec(proj, coords[i, 1], coords[i, 2]) for i in axes(coords, 1)))
    function sea_km(p, q)
        θ = acos(clamp(p' * q, -1, 1))
        θ < 1e-9 && return 0.0
        n = max(1, ceil(Int, θ * EARTH_RADIUS_KM / (dx / 4)))
        w = count(((1:n) .- 0.5) ./ n) do t
            v = (sin((1 - t) * θ) .* p .+ sin(t * θ) .* q) ./ sin(θ)
            return cell_at(_project(proj, v)...) == 0
        end
        return w * θ * EARTH_RADIUS_KM / n
    end
    sides = map(splits) do s
        A, B = split_sides(view(s.cons.split, :, s.k), ix, iy, nx; minpiece)
        return (;
            split=view(s.cons.split, :, s.k), A, B, tA=KDTree(U[:, A]), tB=KDTree(U[:, B])
        )
    end
    return function (j, v)
        c = cell_at(_project(proj, v)...)
        (c == 0 || sides[j].split[c] != 0) && return false
        sd = sides[j]
        a = U[:, sd.A[nn(sd.tA, v)[1]]]
        b = U[:, sd.B[nn(sd.tB, v)[1]]]
        return sea_km(v, a) >= minsea && sea_km(v, b) >= minsea
    end
end

"""
    joint_border_map(J, lines, assemblage; within=40, title="",
                     widths=(1.0, 2.5, 4.0, 5.5), levels=nothing,
                     level_labels=nothing, level_widths=(1.5, 4.0), colors=nothing,
                     strength=nothing, uncertain=nothing, labels=false, coast=nothing,
                     size=(1800, 900))

Every stretch of border drawn once. By default its width and colour are set by the number
of splits with their border within `within` km of it (1, 2, 3, 4 or more).
- `levels`, a level per split (1, 2, ...): a stretch is drawn at the highest level among
  those splits, with `level_widths` and the legend entries `level_labels` (e.g. the rms
  cutoffs of the clusters).
- `colors`, a colour per split: a stretch takes the colour of one of its splits, the one
  of the highest level and then the highest `strength` (e.g. the cluster's highest rms),
  so the strongest split is the one shown. With `labels`, each split's name is written at
  an end of its longest line, in its own colour.
- `uncertain`, a function `(j, v)` as from `border_uncertain`: a stretch is dotted where
  it is uncertain for every split that has its border there.
- `coast`, a vector of land polygons in the map's coordinates: the land is drawn from
  those instead of the grid cells.
Returns the figure, and the output of `border_support`.
"""
function joint_border_map(
    J,
    lines,
    assemblage;
    within=40,
    title="",
    widths=(1.0, 2.5, 4.0, 5.5),
    levels=nothing,
    level_labels=nothing,
    level_widths=(1.5, 4.0),
    colors=nothing,
    strength=nothing,
    uncertain=nothing,
    labels=false,
    coast=nothing,
    size=(1800, 900),
)
    support, first, S = border_support(J, lines; within)
    fig = Figure(; size)
    ax = Axis(fig[1, 1]; title, aspect=DataAspect())
    hidedecorations!(ax)
    if coast === nothing
        draw_land!(ax, assemblage)
    else
        poly!(ax, coast; color=BORDER_LAND, strokecolor=:gray55, strokewidth=0.4)
    end
    n = length(lines)
    lev = something(levels, ones(Int, n))
    str = something(strength, zeros(n))
    if levels === nothing
        legcolors, legwidths = SUPPORT_COLORS, widths
        leglabels = ["1 split", "2 splits", "3 splits", "4 or more"]
    else
        nl = maximum(levels)
        legwidths = level_widths
        legcolors = nl == 2 ? SUPPORT_COLORS[[2, 4]] : fill(SUPPORT_COLORS[4], nl)
        leglabels = something(level_labels, ["level $l" for l in 1:nl])
    end
    colors === nothing || (legcolors = fill(RGBf(0.3, 0.3, 0.3), length(legwidths)))
    # the look of a stretch: (width, colour, dotted, split shown)
    function look(k, q)
        sup = support[k][q]
        dotted = uncertain !== nothing && all(j -> uncertain(j, S[k].U[:, q]), sup)
        if colors !== nothing
            j = sup[argmax([(lev[j], str[j]) for j in sup])]
            w = levels === nothing ? widths[1] : level_widths[lev[j]]
            return (w, colors[j], dotted, j)
        elseif levels === nothing
            c = min(length(sup), 4)
            return (widths[c], SUPPORT_COLORS[c], dotted, 0)
        else
            l = maximum(lev[j] for j in sup)
            return (level_widths[l], legcolors[l], dotted, 0)
        end
    end
    # runs of segments that look the same, from the first split to have them
    pieces = []
    for (k, ls) in enumerate(lines)
        cur, curk, curl = Point2f[], nothing, 0
        for (q, (l, i)) in enumerate(S[k].segs)
            key = first[k][q] ? look(k, q) : nothing
            if key != curk || l != curl
                curk !== nothing && length(cur) > 1 && push!(pieces, (curk, cur))
                cur = key !== nothing ? [ls[l][i - 1]] : Point2f[]
            end
            key !== nothing && push!(cur, ls[l][i])
            curk, curl = key, l
        end
        curk !== nothing && length(cur) > 1 && push!(pieces, (curk, cur))
    end
    sort!(pieces; by=p -> p[1][1])  # wider lines on top
    for ((w, _, _, _), pc) in pieces
        lines!(ax, pc; color=:white, linewidth=w + 2)
    end
    for ((w, c, dotted, _), pc) in pieces
        lines!(ax, pc; color=c, linewidth=w, linestyle=dotted ? :dot : :solid)
    end
    if labels && colors !== nothing
        # each split's name at an end of its longest line, the end with fewer other
        # lines near it, set off outwards along the line
        allpts = [(j, q) for j in 1:n for l in lines[j] for q in l]
        for j in 1:n
            isempty(lines[j]) && continue
            l = lines[j][argmax(_line_length.(lines[j]))]
            length(l) < 4 && continue
            ends = ((l[end], l[end - 3]), (l[1], l[4]))
            crowd = map(ends) do (e, _)
                return count(((jj, q),) -> jj != j && norm(q - e) < 3 * J.dx, allpts)
            end
            e, back = ends[argmin(collect(crowd))]
            d = (e - back) / max(norm(e - back), 1e-9)
            align = (d[1] >= 0 ? :left : :right, d[2] >= 0 ? :bottom : :top)
            text!(
                ax,
                e + 0.4 * J.dx * d;
                text=J.probs[j].name,
                color=colors[j],
                fontsize=13,
                font=:bold,
                strokecolor=:white,
                strokewidth=0.8,
                align,
            )
        end
    end
    border_limits!(ax, assemblage)
    elements = [
        LineElement(; color=legcolors[w], linewidth=legwidths[w]) for
        w in eachindex(leglabels)
    ]
    entries = collect(leglabels)
    if uncertain !== nothing
        push!(
            elements,
            LineElement(;
                color=RGBf(0.3, 0.3, 0.3), linewidth=legwidths[end], linestyle=:dot
            ),
        )
        push!(entries, "place uncertain: unresolved land, both sides across the sea")
    end
    Legend(fig[2, 1], elements, entries; orientation=:horizontal, framevisible=false)
    return fig, support, first, S
end
