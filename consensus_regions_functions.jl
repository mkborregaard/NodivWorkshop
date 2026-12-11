# EXPLORATORY: a biogeographic regionalisation from the consensus SOS splits of the SOS
# clusters, and its maps. Uses `sos_consensus` from the sos-consensus branch of Nodiv.
# See "Regionalisation from the consensus splits" in docs/sos_pattern_grouping_design.md.
# Kept in the workshop until the method settles; general parts may later move to Nodiv
# (classification) and NodivMakie (maps).
#
# The pieces:
# - `region_hierarchy`: regions from the splits of the clusters at one divergence cutoff,
#   subregions inside each from the splits at a lower cutoff
# - `classify_cells`: the classification of cells into regions, transition zones between
#   two neighbouring regions, and undecided cells
# - `draw_regions!`, `draw_disjunct!`, `draw_on_map!`: the maps
# - `cluster_depths`, `depth_table_latex`, `depth_tables_html`: the ages and depths of the
#   clusters' nodes, as tables
#
# The script is consensus_regions.jl.

using Clustering: cutree, hclust
using Colors: LCHab, colordiff

const REGION_UNCLEAR = 0     # no split places the cell clearly
const REGION_CLEAR = 1       # one region fits best
const REGION_TRANSITION = 2  # two neighbouring regions fit equally well
const REGION_MANYWAY = 3     # three or more fit equally well, or a stray cell

# Splits on which two codes are both resolved and on opposite sides (0 = no opinion)
_ndisagree(a, b) = count(k -> a[k] != 0 && b[k] != 0 && a[k] != b[k], eachindex(a))

"""
    grid_index(coords) -> (ix, iy, dx, dy)

The integer grid column and row of every cell of a regular grid, and the grid spacing.
"""
function grid_index(coords)
    dx = minimum(diff(sort(unique(coords[:, 1]))))
    dy = minimum(diff(sort(unique(coords[:, 2]))))
    x0, y0 = minimum(coords[:, 1]), minimum(coords[:, 2])
    ix = round.(Int, (coords[:, 1] .- x0) ./ dx) .+ 1
    iy = round.(Int, (coords[:, 2] .- y0) ./ dy) .+ 1
    return ix, iy, dx, dy
end

"""
    classify_cells(S, cells; minsize, tol=0, grid=nothing, radius=0, minpiece=10)

Classify `cells` (row indices of `S`) by their codes in `S`, a cells × splits matrix of
+1 / -1 / 0 (the `split` of an `SOSConsensus`; 0 = the split has no opinion there).

1. Regions are the groups of codes with at most `tol` disagreements between any two
   (complete linkage, where 0 never disagrees). Each is summarised by its signature: the
   side most of its cells are on, per split.
2. A cell that no split places is `REGION_UNCLEAR`. Every other cell is scored against
   each region it contradicts on at most `tol` splits (agreements minus disagreements with
   the signature). A single best region makes it `REGION_CLEAR`, a tie of two a
   `REGION_TRANSITION` between them, a tie of more `REGION_MANYWAY`.
3. Regions with fewer than `minsize` clear cells are dropped, smallest first, and the
   cells scored again.
4. With `grid = (ix, iy, nx, wrapx)` and `radius > 0`, every cell is scored again against
   only the regions with clear cells within `radius` grid steps (wrapping the columns if
   `wrapx`), so a transition is always between neighbouring regions. A cell with no such
   region keeps its result from step 2.
5. Specks are cleaned up: a connected piece (8 neighbours) of fewer than `minpiece` clear
   cells of a region becomes undecided, and each connected transition zone keeps only
   those of its two regions that have a piece of at least `minpiece` cells within
   `radius` of it (one left: the zone joins it; none: it is undecided).

Returns `(; region, status, candidates, sig)`, indexed by row of `S` (`status` is -1 for
rows not in `cells`). Regions are numbered by size; `candidates` are the tied regions of a
transition; `sig` maps each region to its signature.
"""
function classify_cells(S, cells; minsize, tol=0, grid=nothing, radius=0, minpiece=10)
    n, nsplit = size(S)
    status = fill(-1, n)
    region = zeros(Int, n)
    candidates = [Int[] for _ in 1:n]
    status[cells] .= REGION_UNCLEAR
    say = [i for i in cells if any(!iszero, view(S, i, :))]
    isempty(say) && return (; region, status, candidates, sig=Dict{Int,Vector{Int}}())

    codes = unique([S[i, :] for i in say])
    g = if length(codes) == 1
        [1]
    else
        D = Float64[_ndisagree(a, b) for a in codes, b in codes]
        cutree(hclust(D; linkage=:complete); h=tol + 0.5)
    end
    idx = Dict(c => j for (j, c) in enumerate(codes))
    sigsum = Dict(r => zeros(Int, nsplit) for r in unique(g))
    for i in say
        sigsum[g[idx[S[i, :]]]] .+= view(S, i, :)
    end
    sig = Dict(r => sign.(s) for (r, s) in sigsum)

    nagree(i, r) = count(k -> S[i, k] != 0 && S[i, k] == sig[r][k], 1:nsplit)
    function ndisagree(i, r)
        return count(k -> S[i, k] != 0 && sig[r][k] != 0 && S[i, k] != sig[r][k], 1:nsplit)
    end
    function scored(i)  # the regions the cell may join, and its score for each
        ok = [r for r in keys(sig) if ndisagree(i, r) <= tol]
        isempty(ok) && (ok = collect(keys(sig)))
        return ok, [nagree(i, r) - ndisagree(i, r) for r in ok]
    end
    function place!(i, best)
        region[i] = length(best) == 1 ? only(best) : 0
        status[i] = if length(best) == 1
            REGION_CLEAR
        elseif length(best) == 2
            REGION_TRANSITION
        else
            REGION_MANYWAY
        end
        candidates[i] = sort(best)
        return nothing
    end
    function assign!()
        for i in say
            ok, sc = scored(i)
            place!(i, ok[sc .== maximum(sc)])
        end
    end
    assign!()
    while length(sig) > 1  # drop the smallest region below minsize, and score again
        sizes = Dict(r => count(i -> region[i] == r, say) for r in keys(sig))
        small = [r for r in keys(sig) if sizes[r] < minsize]
        isempty(small) && break
        delete!(sig, argmin(r -> sizes[r], small))
        assign!()
    end

    if grid !== nothing && radius > 0
        ix, iy, nx, wrapx = grid
        pos = Dict((ix[i], iy[i]) => i for i in cells)
        nbr(i, a, b) = get(pos, (wrapx ? mod1(ix[i] + a, nx) : ix[i] + a, iy[i] + b), 0)
        within(i) = (nbr(i, a, b) for a in (-radius):radius, b in (-radius):radius)

        clearof = copy(region)  # the clear cells of the non-spatial pass
        for i in say
            near = Set(clearof[j] for j in within(i) if j > 0 && clearof[j] > 0)
            ok, sc = scored(i)
            loc = [k for k in eachindex(ok) if ok[k] in near]
            isempty(loc) && continue
            top = maximum(sc[loc])
            place!(i, ok[loc][sc[loc] .== top])
        end

        # Connected pieces (8 neighbours) of the cells for which `same(i, j)` holds
        function pieces(start, same)
            seen = falses(n)
            out = Vector{Int}[]
            for i0 in say
                (start(i0) && !seen[i0]) || continue
                piece = Int[]
                stack = [i0]
                seen[i0] = true
                while !isempty(stack)
                    i = pop!(stack)
                    push!(piece, i)
                    for a in -1:1, b in -1:1
                        j = nbr(i, a, b)
                        if j > 0 && !seen[j] && same(i, j)
                            seen[j] = true
                            push!(stack, j)
                        end
                    end
                end
                push!(out, piece)
            end
            return out
        end
        solid = falses(n)
        isclear(i) = status[i] == REGION_CLEAR
        for piece in pieces(isclear, (i, j) -> isclear(j) && region[j] == region[i])
            if length(piece) >= minpiece
                solid[piece] .= true
            else
                for i in piece
                    region[i] = 0
                    status[i] = REGION_MANYWAY
                    candidates[i] = Int[]
                end
            end
        end
        istrans(i) = status[i] == REGION_TRANSITION
        sametrans(i, j) = istrans(j) && candidates[j] == candidates[i]
        for zone in pieces(istrans, sametrans)
            here = Set(region[j] for i in zone for j in within(i) if j > 0 && solid[j])
            keep = [r for r in candidates[first(zone)] if r in here]
            length(keep) == 2 && continue
            for i in zone
                region[i] = length(keep) == 1 ? only(keep) : 0
                status[i] = length(keep) == 1 ? REGION_CLEAR : REGION_MANYWAY
                candidates[i] = keep
            end
        end
    end

    sizes = Dict(r => count(i -> region[i] == r, say) for r in keys(sig))
    order = sort(collect(keys(sig)); by=r -> -sizes[r])
    rank = Dict(r => k for (k, r) in enumerate(order))
    region = [r == 0 ? 0 : rank[r] for r in region]
    candidates = [[rank[r] for r in c] for c in candidates]
    sig = Dict(rank[r] => s for (r, s) in sig)
    return (; region, status, candidates, sig)
end

"""
    region_hierarchy(res, assemblage; T1=2, T2=1.5, simcut, minoverlap, minsize1, minsize2,
                     tol1=0, tol2=0, radius, wrapx, minpiece, consensus...)

Regions from the consensus splits of the SOS clusters of the nodes with RMS-SOS above
`T1`, and subregions inside each region's clear cells from the splits of the clusters
above `T2`. The clusters are complete-linkage clusters at |r| >= `simcut` (as
`sos_clusters`), the splits `sos_consensus` with `minmembers = 2` and the keyword arguments
`consensus` (e.g. `minsos`, `minagreement`). The other arguments go to `classify_cells`,
for the regions (`...1`) and the subregions (`...2`).

Returns `(; l1, sub, substatus, subcandidates, cons1, cons2, coords, ix, iy, dx, dy)`:
`l1` the classification into regions, `sub` / `substatus` / `subcandidates` the subregion
classification of each clear cell.
"""
function region_hierarchy(
    res,
    assemblage;
    T1=2,
    T2=1.5,
    simcut,
    minoverlap,
    minsize1,
    minsize2,
    tol1=0,
    tol2=0,
    radius,
    wrapx,
    minpiece,
    consensus...,
)
    function cons(T)
        div = divergent_nodes(res; by=:rms, threshold=T)
        clusters = sos_clusters(sos_distances(res, div; minoverlap), div; simcut)
        return sos_consensus(res, clusters; minmembers=2, minoverlap, consensus...)
    end
    cons1, cons2 = cons(T1), cons(T2)
    coords = coordinates(assemblage)
    ix, iy, dx, dy = grid_index(coords)
    grid = (ix, iy, maximum(ix), wrapx)
    allcells = collect(axes(coords, 1))
    l1 = classify_cells(
        cons1.split, allcells; minsize=minsize1, tol=tol1, grid, radius, minpiece
    )
    n = length(allcells)
    sub = zeros(Int, n)
    substatus = fill(-1, n)
    subcandidates = [Int[] for _ in 1:n]
    for R in 1:maximum(l1.region; init=0)
        cells = findall(i -> l1.status[i] == REGION_CLEAR && l1.region[i] == R, allcells)
        l2 = classify_cells(
            cons2.split, cells; minsize=minsize2, tol=tol2, grid, radius, minpiece
        )
        sub[cells] .= l2.region[cells]
        substatus[cells] .= l2.status[cells]
        subcandidates[cells] .= l2.candidates[cells]
    end
    return (; l1, sub, substatus, subcandidates, cons1, cons2, coords, ix, iy, dx, dy)
end

"""
    region_summary(h) -> String

The shares of cells that are clear, in a transition, and undecided, and the numbers of
regions and subregions.
"""
function region_summary(h)
    st = h.l1.status
    n = count(>=(0), st)
    share(f) = round(count(f, st) / n; digits=2)
    nsub = length(
        unique(
            (h.l1.region[i], h.sub[i]) for
            i in eachindex(st) if h.substatus[i] == REGION_CLEAR
        ),
    )
    return "$(maximum(h.l1.region; init=0)) regions, $nsub subregions; cells clear " *
           "$(share(==(REGION_CLEAR))), transition $(share(==(REGION_TRANSITION))), " *
           "undecided $(share(s -> s == REGION_UNCLEAR || s == REGION_MANYWAY))"
end

### ---- Colours ---- ###
# Hue: region. Lightness: subregion. Stripes (triangles on coarse grids): a transition
# between two regions. Washed out: in the region, subregion undecided. Light grey:
# undecided between regions, or no clear split.

const REGION_BASE_L = 58.0
const REGION_UNDECIDED = RGBf(0.9, 0.9, 0.9)

function _at_lightness(c, L; chroma=nothing)
    l = convert(LCHab, c)
    return convert(RGBf, LCHab(L, chroma === nothing ? l.c : chroma, l.h))
end
function _shades(base, m)
    m == 1 && return [base]
    Ls = m == 2 ? [40.0, 78.0] : collect(range(32.0, 84.0; length=m))
    return [_at_lightness(base, L) for L in Ls]
end
_washed_out(base) = _at_lightness(base, 72.0; chroma=0.35 * convert(LCHab, base).c)
_faint(base) = _at_lightness(base, 90.0; chroma=0.15 * convert(LCHab, base).c)

"""
    region_hues(h) -> Vector{RGBf}

A colour for every region, at one lightness, chosen greedily (largest region first) so
that regions that border each other or share a transition zone are as far apart in colour
as possible, and all others reasonably apart.
"""
function region_hues(h)
    l1 = h.l1
    n1 = maximum(l1.region; init=0)
    links = Set{Tuple{Int,Int}}()
    link!(a, b) = a != b && a > 0 && b > 0 && push!(links, minmax(a, b))
    tags(i) =
        if l1.status[i] == REGION_CLEAR
            [l1.region[i]]
        elseif l1.status[i] == REGION_TRANSITION
            l1.candidates[i]
        else
            Int[]
        end
    pos = Dict((h.ix[i], h.iy[i]) => i for i in eachindex(h.ix))
    for i in eachindex(h.ix)
        l1.status[i] == REGION_TRANSITION && link!(l1.candidates[i]...)
        for (a, b) in ((1, 0), (0, 1), (1, 1), (1, -1), (2, 0), (0, 2))
            j = get(pos, (h.ix[i] + a, h.iy[i] + b), 0)
            j == 0 && continue
            for x in tags(i), y in tags(j)
                link!(x, y)
            end
        end
    end
    pool = [
        _at_lightness(RGBf(c), REGION_BASE_L) for
        c in cluster_colors(max(2n1 + 8, 24)) if convert(LCHab, RGBf(c)).c > 35
    ]
    hues = Vector{RGBf}(undef, n1)
    used = falses(length(pool))
    for R in 1:n1
        nb = [hues[Q] for Q in 1:(R - 1) if minmax(R, Q) in links]
        others = hues[1:(R - 1)]
        mind(c, qs) = isempty(qs) ? Inf : minimum(colordiff(pool[c], q) for q in qs)
        free = findall(!, used)
        best = free[argmax([min(mind(c, nb), 2 * mind(c, others)) for c in free])]
        hues[R] = pool[best]
        used[best] = true
    end
    return hues
end

# The colour of cell (or climate bin) `i`; `stripe` picks the side of a transition
function region_color(h, hues, i, stripe)
    l1 = h.l1
    st = l1.status[i]
    st == -1 && return nothing
    (st == REGION_UNCLEAR || st == REGION_MANYWAY) && return REGION_UNDECIDED
    if st == REGION_TRANSITION
        a, b = l1.candidates[i]
        return stripe ? hues[a] : hues[b]
    end
    R = l1.region[i]
    h.substatus[i] == REGION_CLEAR || return _washed_out(hues[R])
    nsub = maximum(h.sub[l1.region .== R]; init=1)
    return _shades(hues[R], nsub)[h.sub[i]]
end

_stripe(h, i) = mod(h.ix[i] + h.iy[i], 4) < 2  # diagonal stripes, two cells wide

function _cell_rect(coords, i, dx, dy)
    return Rect2f(coords[i, 1] - dx / 2, coords[i, 2] - dy / 2, dx, dy)
end

# Border segments between grid neighbours i, j where `kind(i, j)` is 1 (thick) or 2 (thin)
function _borders!(ax, coords, ix, iy, dx, dy, kind; lw1, lw2)
    pos = Dict((ix[i], iy[i]) => i for i in eachindex(ix))
    seg1, seg2 = Point2f[], Point2f[]
    for i in eachindex(ix), (a, b) in ((1, 0), (0, 1))
        j = get(pos, (ix[i] + a, iy[i] + b), 0)
        j == 0 && continue
        k = kind(i, j)
        k == 0 && continue
        x, y = coords[i, 1], coords[i, 2]
        p, q = if a == 1
            Point2f(x + dx / 2, y - dy / 2), Point2f(x + dx / 2, y + dy / 2)
        else
            Point2f(x - dx / 2, y + dy / 2), Point2f(x + dx / 2, y + dy / 2)
        end
        push!(k == 1 ? seg1 : seg2, p, q)
    end
    linesegments!(ax, seg2; color=:white, linewidth=lw2)
    linesegments!(ax, seg1; color=:black, linewidth=lw1)
    return nothing
end

# 1 between clear cells of different regions, 2 between clear subregions of one region
function _border_kind(h, i, j)
    l1 = h.l1
    (l1.status[i] == REGION_CLEAR && l1.status[j] == REGION_CLEAR) || return 0
    l1.region[i] != l1.region[j] && return 1
    both = h.substatus[i] == REGION_CLEAR && h.substatus[j] == REGION_CLEAR
    return both && h.sub[i] != h.sub[j] ? 2 : 0
end

"""
    draw_regions!(ax, h, hues; lw1=2.4, lw2=1.1, triangles=false)

The regions and subregions of `h` (from `region_hierarchy`) on its own grid. Transition
cells are striped in the two regions' colours, or with `triangles` (for a coarse grid,
such as the climate bins) each cell is split into a triangle of each.
"""
function draw_regions!(ax, h, hues; lw1=2.4, lw2=1.1, triangles=false)
    keep = [i for i in eachindex(h.ix) if h.l1.status[i] >= 0]
    if triangles
        polys = Makie.GeometryBasics.Polygon{2,Float32}[]
        cols = RGBf[]
        for i in keep
            x, y = h.coords[i, 1], h.coords[i, 2]
            ll = Point2f(x - h.dx / 2, y - h.dy / 2)
            lr = Point2f(x + h.dx / 2, y - h.dy / 2)
            ur = Point2f(x + h.dx / 2, y + h.dy / 2)
            ul = Point2f(x - h.dx / 2, y + h.dy / 2)
            push!(polys, Makie.GeometryBasics.Polygon([ll, ul, ur]))
            push!(polys, Makie.GeometryBasics.Polygon([ll, lr, ur]))
            push!(cols, region_color(h, hues, i, true), region_color(h, hues, i, false))
        end
        poly!(ax, polys; color=cols, strokewidth=0)
    else
        poly!(
            ax,
            [_cell_rect(h.coords, i, h.dx, h.dy) for i in keep];
            color=[region_color(h, hues, i, _stripe(h, i)) for i in keep],
            strokewidth=0,
        )
    end
    _borders!(
        ax, h.coords, h.ix, h.iy, h.dx, h.dy, (i, j) -> _border_kind(h, i, j); lw1, lw2
    )
    return nothing
end

"""
    disjunct_pieces(h; link=3, minpiece=10, wrapx=true) -> Vector{Tuple{Int,Vector{Int}}}

The parts of regions that lie apart from the region's main body: the clear cells of each
region grouped into pieces (cells within `link` grid steps are one piece), and every piece
of at least `minpiece` cells but the largest, as (region, cells).
"""
function disjunct_pieces(h; link=3, minpiece=10, wrapx=true)
    l1 = h.l1
    nx = maximum(h.ix)
    pos = Dict((h.ix[i], h.iy[i]) => i for i in eachindex(h.ix))
    seen = falses(length(h.ix))
    pieces = Tuple{Int,Vector{Int}}[]
    for i0 in eachindex(h.ix)
        (l1.status[i0] == REGION_CLEAR && !seen[i0]) || continue
        R = l1.region[i0]
        members = Int[]
        stack = [i0]
        seen[i0] = true
        while !isempty(stack)
            i = pop!(stack)
            push!(members, i)
            for a in (-link):link, b in (-link):link
                x = wrapx ? mod1(h.ix[i] + a, nx) : h.ix[i] + a
                j = get(pos, (x, h.iy[i] + b), 0)
                if j > 0 && !seen[j] && l1.status[j] == REGION_CLEAR && l1.region[j] == R
                    seen[j] = true
                    push!(stack, j)
                end
            end
        end
        push!(pieces, (R, members))
    end
    out = Tuple{Int,Vector{Int}}[]
    for R in 1:maximum(l1.region; init=0)
        mine = sort([p for p in pieces if p[1] == R]; by=p -> -length(p[2]))
        append!(out, [p for p in mine[2:end] if length(p[2]) >= minpiece])
    end
    return out
end

"""
    draw_disjunct!(ax, h, hues, pieces)

The parts of regions apart from their main body (`disjunct_pieces`) in full colour, every
other cell faded in its region's colour.
"""
function draw_disjunct!(ax, h, hues, pieces)
    l1 = h.l1
    apart = falses(length(h.ix))
    for (_, m) in pieces
        apart[m] .= true
    end
    keep = [i for i in eachindex(h.ix) if l1.status[i] >= 0]
    cols = map(keep) do i
        st = l1.status[i]
        st == REGION_CLEAR &&
            return apart[i] ? hues[l1.region[i]] : _faint(hues[l1.region[i]])
        st == REGION_TRANSITION && return _faint(hues[first(l1.candidates[i])])
        return REGION_UNDECIDED
    end
    poly!(
        ax, [_cell_rect(h.coords, i, h.dx, h.dy) for i in keep]; color=cols, strokewidth=0
    )
    return nothing
end

"""
    climate_bins(birds_g, birds_e) -> Vector{Int}

The climate bin (row of `birds_e`) of every geographic cell, 0 where it has none.
"""
function climate_bins(birds_g, birds_e)
    binpos = Dict(string(s) => k for (k, s) in enumerate(sitestats(birds_e).sites))
    return [ismissing(x) ? 0 : get(binpos, x, 0) for x in sitestats(birds_g).ID_env]
end

"""
    draw_on_map!(ax, birds_g, bins, color_of; borders=nothing, lw1=1.6, lw2=0.6)

Draw a value of the climate bins on the geographic grid: every cell with a bin (`bins`,
from `climate_bins`) gets `color_of(bin, stripe)`. With `borders = h` (the climate
`region_hierarchy`), region and subregion borders between the cells' bins are drawn too.
"""
function draw_on_map!(ax, birds_g, bins, color_of; borders=nothing, lw1=1.6, lw2=0.6)
    coords = coordinates(birds_g)
    ix, iy, dx, dy = grid_index(coords)
    keep = findall(>(0), bins)
    cols = map(keep) do i
        c = color_of(bins[i], mod(ix[i] + iy[i], 4) < 2)
        return c === nothing ? REGION_UNDECIDED : c
    end
    poly!(ax, [_cell_rect(coords, i, dx, dy) for i in keep]; color=cols, strokewidth=0)
    if borders !== nothing
        kind(i, j) =
            bins[i] > 0 && bins[j] > 0 ? _border_kind(borders, bins[i], bins[j]) : 0
        _borders!(ax, coords, ix, iy, dx, dy, kind; lw1, lw2)
    end
    return nothing
end

"""
    region_legend!(position)

The legend of the region maps.
"""
function region_legend!(position)
    blue = RGBf(0.2, 0.4, 0.8)
    entries = [
        PolyElement(; color=_at_lightness(blue, 40.0)),
        PolyElement(; color=_at_lightness(blue, 78.0)),
        PolyElement(; color=_washed_out(_at_lightness(blue, REGION_BASE_L))),
        PolyElement(; color=REGION_UNDECIDED),
    ]
    labels = [
        "subregion: darker /",
        "lighter shade of its region's hue",
        "in the region, subregion undecided",
        "undecided between regions, or no clear split",
    ]
    return Legend(position, entries, labels; orientation=:horizontal, framevisible=false)
end

"""
    cluster_depths(cons, tree)

One row per cluster of `cons` (an `SOSConsensus`): its label, its number of nodes, and the
mean, median, minimum and maximum of their age and depth in `tree`. Age is the time
before present of the node, in the units of the branch lengths (the tree is ultrametric);
depth is the number of nodes between the node and the root (the root has depth 0).
"""
function cluster_depths(cons, tree)
    height = maximum(getheight(tree, leaf) for leaf in getleaves(tree))
    rows = map(eachindex(cons.labels)) do k
        nodes = cons.members[k]
        age = [height - getheight(tree, n) for n in nodes]
        depth = [length(getancestors(tree, n)) for n in nodes]
        return (;
            cluster=cons.labels[k],
            nodes=length(nodes),
            age_mean=mean(age),
            age_median=median(age),
            age_min=minimum(age),
            age_max=maximum(age),
            depth_mean=mean(depth),
            depth_median=median(depth),
            depth_min=minimum(depth),
            depth_max=maximum(depth),
        )
    end
    return DataFrame(rows)
end

const DEPTH_TABLE_NOTE = (
    "Only clusters with at least two nodes are shown. Clusters are numbered in tree " *
    "order, by their most basal node. <i>n</i>, number of divergent nodes in the " *
    "cluster; node age, time before present of the split; depth, number of nodes " *
    "between the node and the root (root = 0)."
)

_fmt1(x) = string(round(x; digits=1))
function _depth_cells(r)
    return (
        string(r.cluster),
        string(r.nodes),
        _fmt1(r.age_mean),
        _fmt1(r.age_median),
        _fmt1(r.age_min) * "–" * _fmt1(r.age_max),
        _fmt1(r.depth_mean),
        _fmt1(r.depth_median),
        string(r.depth_min) * "–" * string(r.depth_max),
    )
end

"""
    depth_table_latex(df, caption; label, note=DEPTH_TABLE_NOTE)

A journal-style LaTeX table (needs the booktabs package) of `df` from `cluster_depths`:
the caption above, spanning headers over the age and depth columns, the note below.
"""
function depth_table_latex(df, caption; label, note=DEPTH_TABLE_NOTE)
    tex(s) = replace(s, "<i>n</i>" => "\$n\$", ">" => "\$>\$", "–" => "--")
    lines = [
        "\\begin{table}[ht]",
        "\\centering",
        "\\caption{$(tex(caption))}",
        "\\label{$label}",
        "\\begin{tabular}{@{}lr@{\\hspace{1.5em}}rrc@{\\hspace{1.5em}}rrc@{}}",
        "\\toprule",
        " & & \\multicolumn{3}{c}{Node age (Myr)} & \\multicolumn{3}{c}{Depth (nodes from root)} \\\\",
        "\\cmidrule(lr){3-5} \\cmidrule(l){6-8}",
        "Cluster & \$n\$ & Mean & Median & Range & Mean & Median & Range \\\\",
        "\\midrule",
    ]
    append!(lines, [tex(join(_depth_cells(r), " & ")) * " \\\\" for r in eachrow(df)])
    append!(
        lines,
        [
            "\\bottomrule",
            "\\end{tabular}",
            "",
            "\\vspace{2pt}\\parbox{\\linewidth}{\\footnotesize \\textit{Note}: $(tex(note))}",
            "\\end{table}",
        ],
    )
    return join(lines, "\n") * "\n"
end

const _DEPTH_TABLE_CSS = """
@page { size: A4; margin: 22mm 20mm; }
body { font-family: "Times New Roman", Times, serif; font-size: 10pt; color: #000; }
.tab { break-inside: avoid; break-after: page; }
.caption { margin: 0 0 4pt 0; line-height: 1.3; }
table { border-collapse: collapse; width: 100%; font-variant-numeric: tabular-nums; }
th, td { padding: 1.6pt 6pt; text-align: right; white-space: nowrap; font-weight: normal; }
th.l, td.l { text-align: left; }
th.c, td.c { text-align: center; }
thead tr.top th { border-top: 1.2pt solid #000; padding-top: 4pt; }
thead tr.top th.grp { border-bottom: 0.5pt solid #000; text-align: center; }
thead tr.sub th { border-bottom: 0.7pt solid #000; padding-bottom: 3pt; }
tbody tr:first-child td { padding-top: 3pt; }
tbody tr:last-child td { border-bottom: 1.2pt solid #000; padding-bottom: 4pt; }
.note { margin-top: 4pt; font-size: 9pt; line-height: 1.3; }
"""

"""
    depth_tables_html(tables; note=DEPTH_TABLE_NOTE)

The same tables as `depth_table_latex` as one HTML page, one table per printed page;
`tables` is a list of `(name, caption, df)`. Print it to PDF from a browser.
"""
function depth_tables_html(tables; note=DEPTH_TABLE_NOTE)
    esc(s) = replace(s, ">" => "&gt;")
    io = IOBuffer()
    print(io, "<!doctype html><html><head><meta charset='utf-8'><style>")
    print(io, _DEPTH_TABLE_CSS, "</style></head><body>\n")
    for (name, caption, df) in tables
        print(io, "<div class='tab'><p class='caption'><b>$name.</b> $(esc(caption))</p>")
        print(
            io,
            "<table><thead><tr class='top'><th class='l' rowspan='2'>Cluster</th>",
            "<th rowspan='2'><i>n</i></th><th></th>",
            "<th class='grp' colspan='3'>Node age (Myr)</th><th></th>",
            "<th class='grp' colspan='3'>Depth (nodes from root)</th></tr>",
            "<tr class='sub'><th></th><th>Mean</th><th>Median</th><th class='c'>Range</th>",
            "<th></th><th>Mean</th><th>Median</th><th class='c'>Range</th></tr></thead><tbody>\n",
        )
        for r in eachrow(df)
            c = _depth_cells(r)
            print(
                io,
                "<tr><td class='l'>$(c[1])</td><td>$(c[2])</td><td></td>",
                "<td>$(c[3])</td><td>$(c[4])</td><td class='c'>$(c[5])</td><td></td>",
                "<td>$(c[6])</td><td>$(c[7])</td><td class='c'>$(c[8])</td></tr>\n",
            )
        end
        print(io, "</tbody></table><p class='note'><i>Note</i>: $note</p></div>\n")
    end
    print(io, "</body></html>\n")
    return String(take!(io))
end
