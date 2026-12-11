# EXPLORATORY: the border between the two sides of each consensus SOS split, as a smooth
# line over the map - an alternative to classifying cells (consensus_regions_functions.jl).
# Uses `sos_consensus` from the sos-consensus branch of Nodiv, and `grid_index` and
# `_cell_rect` from consensus_regions_functions.jl. See "Border lines between the sides of
# a split" in docs/sos_pattern_grouping_design.md. The script is consensus_borders.jl.
#
# The pieces:
# - `border_lines`: the border lines of every split of an `SOSConsensus`
# - `new_splits`: which lines of a finer level are not a repeat of a coarser level's
# - `border_sheet`, `border_overlay`: the maps

using Contour: Contour
using LinearAlgebra: norm
using NearestNeighbors: KDTree, nn

const EARTH_RADIUS_KM = 6371.0

"""
    grid_projection(assemblage) -> (; a, b, c, d)

The cylindrical equal-area projection of a geographic grid, `x = a + b * lon` and
`y = c + d * sin(lat)`, fitted to its cells' coordinates and their `lon` and `lat` in
`sitestats`. Lets distances be measured on the sphere, also over the water between cells.
"""
function grid_projection(assemblage)
    coords = coordinates(assemblage)
    s = sitestats(assemblage)
    one = ones(length(s.lon))
    a, b = hcat(one, s.lon) \ coords[:, 1]
    c, d = hcat(one, sind.(s.lat)) \ coords[:, 2]
    return (; a, b, c, d)
end

# Unit vector on the sphere of the projected point (x, y)
function _unitvec(p, x, y)
    lon = (x - p.a) / p.b
    lat = asind(clamp((y - p.c) / p.d, -1, 1))
    return [cosd(lat) * cosd(lon), cosd(lat) * sind(lon), sind(lat)]
end

# The projected point (x, y) of a unit vector
_project(p, v) = (p.a + p.b * atand(v[2], v[1]), p.c + p.d * v[3])

_arc_km(chord) = 2 * asin(min(chord / 2, 1.0)) * EARTH_RADIUS_KM

# Connected pieces (8 neighbours, columns wrapped across nx) of `cells`
function _connected_pieces(cells, ix, iy, nx)
    pos = Dict((ix[i], iy[i]) => i for i in cells)
    seen = Set{Int}()
    out = Vector{Int}[]
    for i0 in cells
        i0 in seen && continue
        piece = Int[]
        stack = [i0]
        push!(seen, i0)
        while !isempty(stack)
            i = pop!(stack)
            push!(piece, i)
            for a in -1:1, b in -1:1
                j = get(pos, (mod1(ix[i] + a, nx), iy[i] + b), 0)
                if j > 0 && !(j in seen)
                    push!(seen, j)
                    push!(stack, j)
                end
            end
        end
        push!(out, piece)
    end
    return out
end

"""
    split_sides(split, ix, iy, nx; minpiece=10) -> (A, B)

The cells on side A (+1) and side B (-1) of a split (a column of the `split` of an
`SOSConsensus`), without the connected pieces of fewer than `minpiece` cells.
"""
function split_sides(split, ix, iy, nx; minpiece=10)
    function side(v)
        pieces = _connected_pieces(findall(==(v), split), ix, iy, nx)
        return reduce(vcat, filter(p -> length(p) >= minpiece, pieces); init=Int[])
    end
    return side(1), side(-1)
end

# Separable Gaussian blur with standard deviation `sigma` (raster steps): circular along
# the first dimension (longitude), edge values repeated along the second
function _gauss_blur(F, sigma)
    sigma > 0 || return copy(F)
    r = ceil(Int, 3 * sigma)
    w = exp.(-((-r):r) .^ 2 ./ (2 * sigma^2))
    w ./= sum(w)
    nx, ny = size(F)
    G = similar(F)
    for j in 1:ny, i in 1:nx
        G[i, j] = sum(w[k + r + 1] * F[mod1(i + k, nx), j] for k in (-r):r)
    end
    H = similar(F)
    for j in 1:ny, i in 1:nx
        H[i, j] = sum(w[k + r + 1] * G[i, clamp(j + k, 1, ny)] for k in (-r):r)
    end
    return H
end

# Chaikin corner cutting; an open line keeps its end points
function _chaikin(pts, passes; closed=false)
    for _ in 1:passes
        length(pts) < 3 && return pts
        out = closed ? Point2f[] : [first(pts)]
        m = closed ? length(pts) : length(pts) - 1
        for k in 1:m
            p, q = pts[k], pts[mod1(k + 1, length(pts))]
            push!(out, 0.75f0 * p + 0.25f0 * q, 0.25f0 * p + 0.75f0 * q)
        end
        closed ? push!(out, first(out)) : push!(out, last(pts))
        pts = out
    end
    return pts
end

# The parts of a line with xlo <= x <= xhi, cut exactly at the edges
function _clip_x(pts, xlo, xhi)
    out = Vector{Point2f}[]
    cur = Point2f[]
    inside(p) = xlo <= p[1] <= xhi
    for k in eachindex(pts)
        p = pts[k]
        if k > 1
            q = pts[k - 1]
            for e in (xlo, xhi)
                if (q[1] - e) * (p[1] - e) < 0  # the segment crosses the edge
                    t = (e - q[1]) / (p[1] - q[1])
                    c = q + t * (p - q)
                    if inside(q)
                        push!(cur, c)
                        length(cur) > 1 && push!(out, cur)
                        cur = Point2f[]
                    else
                        cur = [c]
                    end
                end
            end
        end
        inside(p) && push!(cur, p)
    end
    length(cur) > 1 && push!(out, cur)
    return out
end

# The flags with every run of `false` shorter than `len` between two `true`s set to true,
# so a line does not flicker on and off where a rule is borderline
function _bridge(flags, pts, len)
    out = copy(flags)
    k = 1
    while k <= length(flags)
        if flags[k]
            k += 1
            continue
        end
        j = k
        while j < length(flags) && !flags[j + 1]
            j += 1
        end
        if k > 1 && j < length(flags) && _line_length(pts[(k - 1):(j + 1)]) < len
            out[k:j] .= true
        end
        k = j + 1
    end
    return out
end

_line_length(pts) = sum(k -> norm(pts[k] - pts[k - 1]), 2:length(pts); init=0.0)

"""
    border_lines(cons, assemblage; smooth=2, minpiece=10, maxdetour=1.15, minlength=5,
                 maxland=2000, maxgap=Inf, maxwater=Inf, refine=2, passes=3) -> Vector

The border between side A and side B of every split of `cons` (an `SOSConsensus` over
the cells of the geographic grid `assemblage`), as smooth lines in the map's projected
coordinates. Each entry is a vector of lines (vectors of `Point2f`), or `nothing` when
the split has fewer than `minpiece` cells on one side.

The border is the zero contour of `d_A - d_B`, the great-circle distance to the nearest
cell of side A minus that to the nearest cell of side B, evaluated on a raster `refine`
times finer than the grid that covers the whole globe, water included. It runs midway
between the two sides: through the middle of a band of unresolved cells, and through the
middle of the sea between two sides on different continents. Before contouring:
- the connected pieces of either side with fewer than `minpiece` cells are left out;
- the field is smoothed by a Gaussian with standard deviation `smooth` grid cells.

The contour is kept only where it lies between the two sides, in a gap the split speaks
for:
- it is near the shortest path between the nearest A and the nearest B cell: the way from
  one to the other through the point is at most `maxdetour` times longer (1.15 is the
  detour of a point where the two directions are 120° apart, in the plane), plus
  `smooth + 1` grid cells for the cells' size and the shift of the smoothed contour where
  A and B touch. This trims
  the tails where the contour leaves the gap, and the lines on the far side of the globe,
  where the two sides meet again the long way round;
- the great circles from the point to those two cells cross at most `maxland` km of land
  where fewer than `cons.minmembers` members have an SOS. Water is free, however wide,
  and so are unresolved cells where enough members have an SOS. This keeps the line out of
  land the split does not cover, and off the far side of the globe, behind a continent.
- optionally, the gap is at most `maxgap` km wide (the way from the nearest A cell to the
  nearest B cell through the point); by default any width;
- optionally, those two great circles cross at most `maxwater` km of sea (no grid cell).
  For terrestrial organisms a border may lie anywhere in a sea gap, so a line across a
  wide sea says only that the two sides differ; by default any width.

Gaps in a line shorter than `minlength` grid cells are bridged, and lines shorter than
that are dropped. Each line is smoothed by `passes`
rounds of Chaikin corner cutting and cut at the map's left and right edges.
"""
function border_lines(
    cons,
    assemblage;
    smooth=2,
    minpiece=10,
    maxdetour=1.15,
    minlength=5,
    maxland=2000,
    maxgap=Inf,
    maxwater=Inf,
    refine=2,
    passes=3,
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

    # The raster: periodic in x, from a few cells below the grid to near the poles
    hx, hy = dx / refine, dy / refine
    xs = [xlo + (k - 0.5) * hx for k in 1:(nx * refine)]
    ybot = max(ylo - 5dy, proj.c - proj.d * sind(88))
    ytop = min(ylo + maximum(iy) * dy + 5dy, proj.c + proj.d * sind(88))
    ys = collect(ybot:hy:ytop)
    nodes = [_unitvec(proj, x, y) for x in xs, y in ys]
    pad = ceil(Int, 3 * smooth * refine) + 2
    xpad = [xs[1] .- (pad:-1:1) .* hx; xs; xs[end] .+ (1:pad) .* hx]
    wrapcols = [mod1(k - pad, length(xs)) for k in eachindex(xpad)]
    step = dx / 4  # km between the samples along a line of sight
    slack = (smooth + 1) * dx / EARTH_RADIUS_KM  # radians, see `maxdetour`

    out = Union{Nothing,Vector{Vector{Point2f}}}[]
    for k in axes(cons.split, 2)
        A, B = split_sides(view(cons.split, :, k), ix, iy, nx; minpiece)
        if length(A) < minpiece || length(B) < minpiece
            push!(out, nothing)
            continue
        end
        treeA, treeB = KDTree(U[:, A]), KDTree(U[:, B])
        F = map(nodes) do p
            _, da = nn(treeA, p)
            _, db = nn(treeB, p)
            return _arc_km(da) - _arc_km(db)
        end
        F = _gauss_blur(F, smooth * refine)
        Fpad = F[wrapcols, :]

        # km of land the consensus does not speak for (fewer than `minmembers` members) and
        # km of sea on the great circle from unit vector p to unit vector q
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
        function keep(pt)
            p = _unitvec(proj, pt[1], pt[2])
            ia, _ = nn(treeA, p)
            ib, _ = nn(treeB, p)
            a, b = U[:, A[ia]], U[:, B[ib]]
            # p is near the shortest path between a and b: going through it is a detour
            # of at most `maxdetour` (on the far side of the globe it is a long way round)
            da, db = acos(clamp(a' * p, -1, 1)), acos(clamp(b' * p, -1, 1))
            (da + db) * EARTH_RADIUS_KM <= maxgap || return false
            between = da + db <= maxdetour * acos(clamp(a' * b, -1, 1)) + slack
            between || return false
            (la, wa), (lb, wb) = path_km(p, a), path_km(p, b)
            return la + lb <= maxland && wa + wb <= maxwater
        end

        lines = Vector{Point2f}[]
        for line in Contour.lines(Contour.contour(xpad, ys, Fpad, 0.0))
            cx, cy = Contour.coordinates(line)
            pts = Point2f.(cx, cy)
            flags = _bridge(keep.(pts), pts, minlength * dx)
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
                _line_length(run) >= minlength * dx || continue
                append!(lines, _clip_x(_chaikin(run, passes; closed), xlo, xhi))
            end
        end
        push!(out, filter(l -> _line_length(l) > 0, lines))
    end
    return out
end

"""
    line_overlap(l1, l2; within=300) -> Float64

The share of the length of the lines `l1` that lies within `within` map units (km) of the
lines `l2` (entries of `border_lines`).
"""
function line_overlap(l1, l2; within=300)
    (l1 === nothing || l2 === nothing || isempty(l1) || isempty(l2)) && return 0.0
    tree = KDTree(reduce(hcat, [Float64[p[1], p[2]] for l in l2 for p in l]))
    near, total = 0.0, 0.0
    for l in l1, k in 2:length(l)
        len = norm(l[k] - l[k - 1])
        mid = (l[k] + l[k - 1]) / 2
        _, d = nn(tree, Float64[mid[1], mid[2]])
        total += len
        d <= within && (near += len)
    end
    return total > 0 ? near / total : 0.0
end

"""
    new_splits(lines_fine, lines_coarse; within=300, maxshare=0.75) -> (keep, best)

Which border lines of a finer level (e.g. the clusters at rms > 1.5) are not a repeat of
one at a coarser level (rms > 2): a fine split repeats a coarse one when at least
`maxshare` of its line length lies within `within` km of that split's lines
(`line_overlap`). `best` is each fine split's highest share and the coarse split it is to.
Splits without a line are not kept.
"""
function new_splits(lines_fine, lines_coarse; within=300, maxshare=0.75)
    best = map(lines_fine) do l
        shares = [line_overlap(l, lc; within) for lc in lines_coarse]
        j = argmax(shares)
        return (; share=shares[j], coarse=j)
    end
    keep = [
        l !== nothing && !isempty(l) && b.share < maxshare for
        (l, b) in zip(lines_fine, best)
    ]
    return keep, best
end

### ---- Maps ---- ###

const BORDER_LAND = RGBf(0.86, 0.86, 0.86)

"""
    land_polygons(file, assemblage) -> Vector{Polygon}

The land polygons of a shapefile in longitude and latitude (e.g. Natural Earth's land), in
the map coordinates of the geographic grid `assemblage`, to draw the land with its real
coastline (the `coast` of `joint_border_map`). Holes in the land, such as the Caspian Sea,
are kept.
"""
function land_polygons(file, assemblage)
    proj = grid_projection(assemblage)
    tomap(p) = Point2f(proj.a + proj.b * p.x, proj.c + proj.d * sind(clamp(p.y, -90, 90)))
    polys = Makie.GeometryBasics.Polygon{2,Float32}[]
    for g in Shapefile.shapes(Shapefile.Table(file))
        g === nothing && continue
        bounds = [g.parts .+ 1; length(g.points) + 1]
        exterior, holes = Point2f[], Vector{Point2f}[]
        for r in eachindex(g.parts)
            ring = [tomap(g.points[i]) for i in bounds[r]:(bounds[r + 1] - 1)]
            # shoelace area: outer rings run clockwise (negative), holes anticlockwise
            area = sum(
                ring[i][1] * ring[mod1(i + 1, end)][2] -
                ring[mod1(i + 1, end)][1] * ring[i][2] for i in eachindex(ring)
            )
            if area < 0 || isempty(exterior)
                isempty(exterior) ||
                    push!(polys, Makie.GeometryBasics.Polygon(exterior, holes))
                exterior, holes = ring, Vector{Point2f}[]
            else
                push!(holes, ring)
            end
        end
        isempty(exterior) || push!(polys, Makie.GeometryBasics.Polygon(exterior, holes))
    end
    return polys
end

# The axis limits of the map of a geographic grid
function border_limits!(ax, assemblage)
    coords = coordinates(assemblage)
    ix, iy, dx, dy = grid_index(coords)
    xlo, ylo = minimum(coords[:, 1]) - dx / 2, minimum(coords[:, 2]) - dy / 2
    limits!(ax, xlo, xlo + maximum(ix) * dx, ylo, ylo + maximum(iy) * dy)
    return nothing
end

"""
    draw_land!(ax, assemblage; color=BORDER_LAND)

Every cell of the geographic grid in one colour, as the background of the lines.
"""
function draw_land!(ax, assemblage; color=BORDER_LAND)
    coords = coordinates(assemblage)
    _, _, dx, dy = grid_index(coords)
    poly!(
        ax, [_cell_rect(coords, i, dx, dy) for i in axes(coords, 1)]; color, strokewidth=0
    )
    return nothing
end

"""
    draw_border_lines!(ax, lines; color=:black, linewidth=2, label=nothing, labelsize=12)

A split's border lines (one entry of `border_lines`) over a thin white halo, with
`label` at the middle of its longest line.
"""
function draw_border_lines!(
    ax, lines; color=:black, linewidth=2, label=nothing, labelsize=12
)
    (lines === nothing || isempty(lines)) && return nothing
    for l in lines
        lines!(ax, l; color=:white, linewidth=linewidth + 2)
    end
    for l in lines
        lines!(ax, l; color, linewidth)
    end
    if label !== nothing
        l = argmax(_line_length, lines)
        text!(
            ax,
            l[cld(length(l), 2)];
            text=label,
            color,
            fontsize=labelsize,
            font=:bold,
            align=(:center, :bottom),
            offset=(0, 3),
        )
    end
    return nothing
end

"""
    border_sheet(cons, lines, assemblage, title; ncol, panel)

One small map per split of `cons`: side A red, B blue, unresolved grey, not covered
white, and its border `lines` (from `border_lines`) in black.
"""
function border_sheet(cons, lines, assemblage, title; ncol, panel)
    colors = (A=:firebrick, B=:royalblue, unresolved=:gray75)
    cmap = cgrad([colors.B, colors.unresolved, colors.A], 3; categorical=true)
    m = length(cons.labels)
    nrow = cld(m, ncol)
    fig = Figure(; size=(panel[1] * ncol, panel[2] * nrow + 80))
    for k in 1:m
        v = [
            cons.coverage[i, k] == 0 ? NaN : Float64(cons.split[i, k]) for
            i in axes(cons.split, 1)
        ]
        names = [
            replace(n, "Node " => "") * (s < 0 ? "⁻" : "") for
            (n, s) in zip(cons.members[k], cons.orientation[k])
        ]
        note = lines[k] === nothing ? " (one-sided: no border)" : ""
        ax = Axis(
            fig[fldmod1(k, ncol)...];
            title="$(cons.labels[k]): " * join(names, ", ") * note,
            titlesize=10,
            aspect=DataAspect(),
        )
        hidedecorations!(ax)
        sitemap!(
            ax, v, assemblage; colormap=cmap, colorrange=(-1.5, 1.5), empty_color=:white
        )
        draw_border_lines!(ax, lines[k]; linewidth=2)
        border_limits!(ax, assemblage)
    end
    Legend(
        fig[nrow + 1, 1:ncol],
        [
            [PolyElement(; color=colors[c]) for c in (:A, :B, :unresolved)]
            LineElement(; color=:black, linewidth=2)
        ],
        ["A", "B", "unresolved", "border"];
        orientation=:horizontal,
        framevisible=false,
    )
    Label(fig[0, 1:ncol], title; fontsize=16, font=:bold)
    return fig
end

"""
    border_overlay(levels, assemblage; title="", size=(1800, 900))

The border lines of several sets of splits on one map, e.g. thick for the clusters at
rms > 2 and thin for those at rms > 1.5. `levels` is a vector of named tuples
`(; name, cons, lines, keep, linewidth)`: `keep` picks the splits to draw (all if
`nothing`). Each line has a colour of its own and is labelled `name·cluster`.
"""
function border_overlay(levels, assemblage; title="", size=(1800, 900))
    fig = Figure(; size)
    ax = Axis(fig[1, 1]; title, aspect=DataAspect())
    hidedecorations!(ax)
    draw_land!(ax, assemblage)
    drawn = [
        [
            k for k in eachindex(L.lines) if L.lines[k] !== nothing &&
                !isempty(L.lines[k]) &&
                (L.keep === nothing || L.keep[k])
        ] for L in levels
    ]
    colors = cluster_colors(max(sum(length, drawn), 1))
    c = 0
    for (L, ks) in zip(levels, drawn), k in ks
        c += 1
        draw_border_lines!(
            ax,
            L.lines[k];
            color=colors[c],
            linewidth=L.linewidth,
            label="$(L.name)·$(L.cons.labels[k])",
            labelsize=L.linewidth > 2 ? 14 : 11,
        )
    end
    border_limits!(ax, assemblage)
    Legend(
        fig[2, 1],
        [LineElement(; color=:gray30, linewidth=L.linewidth) for L in levels],
        ["clusters at rms > $(L.name)" for L in levels];
        orientation=:horizontal,
        framevisible=false,
    )
    return fig
end
