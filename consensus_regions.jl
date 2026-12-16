# The SOS consensus regions: one consensus split per SOS cluster, and a regionalisation
# from those splits, with regions, subregions, transitions between neighbouring regions
# and undecided cells, in geographic and climate space. Its companion consensus_borders.jl
# draws the borders of the same splits as lines instead. The helpers are in
# consensus_regions_functions.jl. See docs/sos_pattern_grouping_design.md and
# docs/regionalisation_status.md.
#
# Run script.jl first, up to and including its last block, which saves the SOS clusters to
# data/script_results.jld2. This script saves its own results to
# data/consensus_regions.jld2 at the end, for consensus_borders.jl.
# Plotting is Makie, as in script.jl: work through it interactively in the REPL or VS Code,
# a line or a block at a time; each figure is kept in a variable.
#
# EXPLORATORY: needs `sos_consensus` from the sos-consensus branch of Nodiv, which is not
# released yet. The workshop pins the released Nodiv, so run this in a throwaway
# environment with Nodiv developed from that branch (never commit that environment).

# CairoMakie only for saving vector (PDF) files; GLMakie saves raster formats
using CairoMakie: CairoMakie
using CSV
using DataFrames
using GLMakie
using JLD2
using Nodiv
using NodivMakie
using Phylo
using SpatialEcology
using Statistics
# Loading a backend activates it, so make sure GLMakie is the one
GLMakie.activate!()

include("functions.jl")
include("consensus_regions_functions.jl")

set_theme!(; colormap=Reverse(:Spectral))

### ---- Load the objects, the node analysis and the results of script.jl ---- ###

# data/objects.jld2 is written by create_objects.jl, data/node_analysis_nodiv0.4.jld2
# and data/script_results.jld2 by script.jl (its last block saves the clusters)
const OBJECTFILE = "data/objects.jld2"
const CACHEFILE = "data/node_analysis_nodiv0.4.jld2"
const SCRIPTFILE = "data/script_results.jld2"
tree, birds_e, birds_g = load(OBJECTFILE, "tree", "birds_e", "birds_g")
res_e, res_g = load(CACHEFILE, "res_e", "res_g")

# The settings and the SOS clusters of script.jl, at rms > THRESHOLD and > LOWTHRESHOLD
const METRIC, THRESHOLD, LOWTHRESHOLD, MINOVERLAP, SIMCUT = load(
    SCRIPTFILE, "METRIC", "THRESHOLD", "LOWTHRESHOLD", "MINOVERLAP", "SIMCUT"
)
divergent_g, clusters_g, clusters_e, lowclusters_g = load(
    SCRIPTFILE, "divergent_g", "clusters_g", "clusters_e", "lowclusters_g"
)

### ---- Consensus splits per cluster (step 1 towards a regionalisation) ---- ###
# EXPLORATORY: needs `sos_consensus` from the sos-consensus branch of Nodiv (Pkg.develop it
# locally; do not commit that). Each cluster of more than one node gets one consensus SOS
# map: the members oriented to agree (the sign of an SOS is arbitrary per node), then
# averaged per cell over the members with an SOS there. Its sign splits the map into area
# A (where the cluster's first member, in tree order, has its first daughter over-
# represented) and area B. A cell is unresolved when fewer than CONS_MINMEMBERS members
# have an SOS there, when fewer than a share CONS_MINAGREEMENT of them have the sign of the
# mean, or when the mean is below CONS_MINSOS. Cells no member covers are left white.
# Clusters pairing a near-global node with regional ones are resolved only where they
# overlap; elsewhere only one node speaks. See docs/sos_pattern_grouping_design.md.
const CONS_MINMEMBERS = 2
const CONS_MINAGREEMENT = 0.5
const CONS_MINSOS = 0.0
consensus_options = (;
    minmembers=CONS_MINMEMBERS,
    minagreement=CONS_MINAGREEMENT,
    minsos=CONS_MINSOS,
    minoverlap=MINOVERLAP,
)
cons_g = sos_consensus(res_g, clusters_g; consensus_options...)
cons_e = sos_consensus(res_e, clusters_e; consensus_options...)
# Geography also at rms > LOWTHRESHOLD, the level of the subregions below; climate only at
# rms > THRESHOLD, as it has many more clusters at the lower cut
cons_low_g = sos_consensus(res_g, lowclusters_g; consensus_options...)
display(cons_g)
display(cons_e)

# One small map per cluster: A red, B blue, unresolved grey, not covered white. The members
# whose SOS was flipped to agree are marked ⁻.
function consensus_sheet(cons, birds, title; ncol, panel)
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
        ax = Axis(
            fig[fldmod1(k, ncol)...];
            title="$(cons.labels[k]): " * join(names, ", "),
            titlesize=10,
            aspect=DataAspect(),
        )
        hidedecorations!(ax)
        sitemap!(ax, v, birds; colormap=cmap, colorrange=(-1.5, 1.5), empty_color=:white)
    end
    Legend(
        fig[nrow + 1, 1:ncol],
        [PolyElement(; color=colors[c]) for c in (:A, :B, :unresolved)],
        ["A (first member's first daughter over-represented)", "B", "unresolved"];
        orientation=:horizontal,
        framevisible=false,
    )
    Label(fig[0, 1:ncol], title; fontsize=16, font=:bold)
    return fig
end
consensus_g = consensus_sheet(
    cons_g,
    birds_g,
    "Geographic: consensus SOS split per cluster, $METRIC > $THRESHOLD";
    ncol=2,
    panel=(800, 420),
)
consensus_g
save("figures/Geo SOS consensus splits $METRIC $THRESHOLD.png", consensus_g)
consensus_low_g = consensus_sheet(
    cons_low_g,
    birds_g,
    "Geographic: consensus SOS split per cluster, $METRIC > $LOWTHRESHOLD";
    ncol=3,
    panel=(700, 380),
)
consensus_low_g
save("figures/Geo SOS consensus splits $METRIC $LOWTHRESHOLD.png", consensus_low_g)
consensus_e = consensus_sheet(
    cons_e,
    birds_e,
    "Environmental: consensus SOS split per cluster, $METRIC > $THRESHOLD";
    ncol=5,
    panel=(360, 320),
)
consensus_e
save("figures/Env SOS consensus splits $METRIC $THRESHOLD.png", consensus_e)

### ---- Mean consensus SOS per cluster, and the clusters' place in the tree ---- ###
# EXPLORATORY (needs `sos_consensus`, as above). The consensus SOS itself rather than its
# sign: the mean of the oriented members' SOS, on one colour scale for all clusters of a
# space, clipped at the 98th percentile of |mean|. A cell seen by fewer than
# CONS_MINMEMBERS members is grey, as its "mean" would be one node's SOS. Geography at
# rms > LOWTHRESHOLD (cons_low_g above), climate at rms > THRESHOLD.

# One map per cluster. With `previous` (the divergent nodes of a stricter cut) the titles
# count the nodes new at this cut, and clusters made only of new nodes are titled orange.
function mean_consensus_sheet(cons, birds, title; ncol, panel, previous=nothing)
    vals = filter(!isnan, vec(cons.consensus))
    lim = ceil(2 * quantile(abs.(vals), 0.98)) / 2
    cmap = cgrad([:royalblue4, :royalblue, RGBf(0.92, 0.91, 0.88), :firebrick, :darkred])
    m = length(cons.labels)
    nrow = cld(m, ncol)
    fig = Figure(; size=(panel[1] * ncol, panel[2] * nrow + 120))
    for k in 1:m
        members = cons.members[k]
        cov = cons.coverage[:, k]
        seen = [c >= 1 ? 0.0 : NaN for c in cov]
        v = [
            c >= cons.minmembers ? clamp(x, -lim, lim) : NaN for
            (c, x) in zip(cov, cons.consensus[:, k])
        ]
        t = "C$(cons.labels[k]) (n=$(length(members))"
        onlynew = false
        if previous !== nothing
            nnew = count(n -> !(n in previous), members)
            onlynew = nnew == length(members)
            t =
                "C$(cons.labels[k])" *
                (onlynew ? " NEW" : "") *
                " (n=$(length(members)), $nnew new"
        end
        ax = Axis(
            fig[fldmod1(k, ncol)...];
            title=t * ")",
            titlesize=11,
            titlecolor=onlynew ? :darkorange3 : :black,
            aspect=DataAspect(),
        )
        hidedecorations!(ax)
        sitemap!(
            ax,
            seen,
            birds;
            colormap=[:gray70, :gray70],
            colorrange=(-1, 1),
            empty_color=:white,
        )
        sitemap!(
            ax, v, birds; colormap=cmap, colorrange=(-lim, lim), empty_color=:transparent
        )
    end
    Colorbar(
        fig[nrow + 1, 1:ncol];
        colormap=cmap,
        limits=(-lim, lim),
        vertical=false,
        flipaxis=false,
        width=Relative(0.8),
        label="mean SOS of the cluster's members (oriented; red = A, the first member's first " *
              "daughter over-represented; clipped at ±$lim)\ngrey = fewer than " *
              "$(cons.minmembers) members cover the cell; white = none",
    )
    Label(fig[0, 1:ncol], title; fontsize=16, font=:bold)
    return fig
end
mean_consensus_low_g = mean_consensus_sheet(
    cons_low_g,
    birds_g,
    "Geographic consensus SOS (mean of members), rms > $LOWTHRESHOLD " *
    "($(length(cons_low_g.labels)) clusters; orange = only nodes with " *
    "$LOWTHRESHOLD < rms ≤ $THRESHOLD)";
    ncol=5,
    panel=(420, 230),
    previous=Set(divergent_g),
)
mean_consensus_low_g
save("figures/Geo SOS consensus mean rms $LOWTHRESHOLD.png", mean_consensus_low_g)
mean_consensus_e = mean_consensus_sheet(
    cons_e,
    birds_e,
    "Climate-space consensus SOS (mean of members), rms > $THRESHOLD " *
    "($(length(cons_e.labels)) clusters; PC1 × PC2)";
    ncol=5,
    panel=(360, 330),
)
mean_consensus_e
save("figures/Env SOS consensus mean rms $THRESHOLD.png", mean_consensus_e)

# Why clusters that look alike on the sheet above stay apart. Complete linkage merges two
# clusters only if every member of one has |r| >= SIMCUT with every member of the other,
# and the mean hides members that disagree. One column per cluster: its consensus on top,
# each member's SOS below (oriented as in the consensus, titled with the node), all on the
# colour scale of the mean sheet. Whole clusters are flipped to agree with the first one.
# Each member gives its lowest |r| with every other cluster (and with whom) and within its
# own; orange marks the members with |r| < SIMCUT against another cluster, the ones that
# keep the clusters apart. |r| between two nodes is over the cells both cover.
function cluster_comparison(cons, clusters, sos, birds, labels; ncolsub=2, panel=(330, 175))
    vals = filter(!isnan, vec(cons.consensus))
    lim = ceil(2 * quantile(abs.(vals), 0.98)) / 2    # as in mean_consensus_sheet
    cmap = cgrad([:royalblue4, :royalblue, RGBf(0.92, 0.91, 0.88), :firebrick, :darkred])
    idx = Dict(n => i for (i, n) in enumerate(clusters.nodes))
    S = sos_similarity.(clusters.distances)
    r2(x) = string(round(x; digits=2))
    ks = [findfirst(==(c), cons.labels) for c in labels]
    shared(k1, k2) =
        (cons.coverage[:, k1] .>= cons.minmembers) .&
        (cons.coverage[:, k2] .>= cons.minmembers)
    consensus_r(k1, k2) =
        cor(cons.consensus[shared(k1, k2), k1], cons.consensus[shared(k1, k2), k2])
    flips = [consensus_r(ks[1], k) < 0 ? -1 : 1 for k in ks]
    function drawmap!(ax, v, background)
        hidedecorations!(ax)
        hidespines!(ax)
        sitemap!(
            ax,
            background,
            birds;
            colormap=[:gray86, :gray62],
            colorrange=(0, 1),
            empty_color=:white,
        )
        return sitemap!(
            ax,
            [isnan(x) ? NaN : clamp(x, -lim, lim) for x in v],
            birds;
            colormap=cmap,
            colorrange=(-lim, lim),
            empty_color=:transparent,
        )
    end

    maxm = maximum(length(cons.members[k]) for k in ks)
    nrow = 2 + cld(maxm, ncolsub)    # the consensus takes two rows
    fig = Figure(; size=(panel[1] * ncolsub * length(ks) + 60, panel[2] * nrow + 170))
    for (b, (c, k, f)) in enumerate(zip(labels, ks, flips))
        col0 = (b - 1) * ncolsub
        others = [(c2, k2) for (c2, k2) in zip(labels, ks) if c2 != c]
        cov = cons.coverage[:, k]
        ax = Axis(
            fig[1:2, (col0 + 1):(col0 + ncolsub)];
            title="C$c consensus (mean of $(length(cons.members[k])) members)" *
                  (f < 0 ? ", flipped" : ""),
            titlesize=14,
            subtitle=join(
                [
                    "|r| with C$c2's consensus: $(r2(abs(consensus_r(k, k2))))" for
                    (c2, k2) in others
                ],
                "\n",
            ),
            subtitlesize=11,
            aspect=DataAspect(),
        )
        drawmap!(
            ax,
            [
                n >= cons.minmembers ? f * x : NaN for
                (n, x) in zip(cov, cons.consensus[:, k])
            ],
            [n >= 1 ? 1.0 : 0.0 for n in cov],
        )
        for (j, (node, o)) in enumerate(zip(cons.members[k], cons.orientation[k]))
            row, col = fldmod1(j, ncolsub)
            lines = String[]
            weak = false
            for (c2, k2) in others
                rmin, nmin = minimum((S[idx[node], idx[n2]], n2) for n2 in cons.members[k2])
                weak |= rmin < clusters.simcut
                push!(lines, "min |r| with C$c2: $(r2(rmin)) ($nmin)")
            end
            within = minimum(S[idx[node], idx[n2]] for n2 in cons.members[k] if n2 != node)
            push!(lines, "min |r| within C$c: $(r2(within))")
            ax = Axis(
                fig[2 + row, col0 + col];
                title=node * (o * f < 0 ? " ⁻" : ""),
                titlesize=12,
                titlecolor=weak ? :darkorange3 : :black,
                subtitle=join(lines, "\n"),
                subtitlesize=9,
                subtitlecolor=weak ? :darkorange3 : :gray30,
                aspect=DataAspect(),
            )
            drawmap!(ax, f * o .* sos[node], zeros(length(sos[node])))
        end
    end
    Colorbar(
        fig[nrow + 1, :];
        colormap=cmap,
        limits=(-lim, lim),
        vertical=false,
        flipaxis=false,
        width=Relative(0.6),
        label="SOS, oriented (⁻ = sign flipped to agree; clipped at ±$lim). Consensus: dark " *
              "grey = fewer than $(cons.minmembers) members cover the cell. Members: light " *
              "grey = site without an SOS for that node.\nOrange = the node has |r| < " *
              "$(clusters.simcut) with at least one member of another cluster, which keeps " *
              "the clusters apart under complete linkage. |r| between nodes over the cells " *
              "both cover.",
    )
    colgap!(fig.layout, 8)
    for b in 1:(length(ks) - 1)
        colgap!(fig.layout, b * ncolsub, 40)
    end
    return fig
end
# Pairs that look alike on the geographic sheet at rms > LOWTHRESHOLD. The cluster labels
# are those of that sheet, so check them against it if the clusters change.
for labels in ([17, 11], [21, 24, 36], [1, 5], [22, 26], [5, 9])
    fig = cluster_comparison(cons_low_g, lowclusters_g, res_g.sos, birds_g, labels)
    name = join("C" .* string.(labels), " ")
    Label(
        fig[0, :],
        "Geographic SOS clusters (rms > $LOWTHRESHOLD): " *
        join("C" .* string.(labels), " vs ");
        fontsize=18,
        font=:bold,
    )
    save("figures/Geo SOS cluster comparison $name.png", fig)
end

# Age and depth in the tree of each cluster's nodes, as journal-style tables: LaTeX
# (booktabs) for a manuscript, and HTML to print to PDF from a browser.
depths_low_g = cluster_depths(cons_low_g, tree)
depths_e = cluster_depths(cons_e, tree)
CSV.write("figures/Cluster depths geo rms $LOWTHRESHOLD.csv", depths_low_g)
CSV.write("figures/Cluster depths env rms $THRESHOLD.csv", depths_e)
depth_tables = [
    (
        "Table 1",
        "Phylogenetic position of the nodes in each cluster of similar geographic SOS " *
        "patterns (RMS-SOS > $LOWTHRESHOLD).",
        depths_low_g,
    ),
    (
        "Table 2",
        "Phylogenetic position of the nodes in each cluster of similar climate-space SOS " *
        "patterns (RMS-SOS > $THRESHOLD).",
        depths_e,
    ),
]
write(
    "figures/Cluster depth tables.tex",
    "% requires \\usepackage{booktabs}\n\n" * join(
        [
            depth_table_latex(df, caption; label="tab:cluster-depths-$k") for
            (k, (_, caption, df)) in enumerate(depth_tables)
        ],
        "\n",
    ),
)
write("figures/Cluster depth tables.html", depth_tables_html(depth_tables))

### ---- Regionalisation from the consensus splits (step 2) ---- ###
# EXPLORATORY (consensus_regions_functions.jl; needs the sos-consensus branch of Nodiv). The
# consensus splits of the clusters are stacked: regions come from the splits of the clusters
# at rms > 2, subregions inside each region from those at rms > 1.5. Each cell is scored
# against the regions within REGION_RADIUS grid steps by how many splits it shares their
# side of: one best region places it clearly, a tie of two makes it a transition between
# those neighbours, and the rest is undecided. Strict thresholds for the splits, so cells
# with a weak or contested consensus have no say. See "Regionalisation from the consensus
# splits" in docs/sos_pattern_grouping_design.md.
#
# Hue: region; lightness: subregion (white borders); stripes (triangles in climate space):
# transition between two neighbouring regions; washed out: subregion undecided; light
# grey: undecided between regions, or no clear split.
const REGION_STRICT = (; minsos=1.0, minagreement=0.75)
const REGION_RADIUS = 5    # geographic grid steps, ~500 km
const REGION_MINPIECE = 10 # smaller pieces of a region are specks, undecided
regions_g = region_hierarchy(
    res_g,
    birds_g;
    simcut=SIMCUT,
    minoverlap=MINOVERLAP,
    minsize1=50,
    minsize2=30,
    radius=REGION_RADIUS,
    wrapx=true,  # the grid spans the globe: Beringia is one neighbourhood
    minpiece=REGION_MINPIECE,
    REGION_STRICT...,
)
println("Geographic regions: ", region_summary(regions_g))
hues_g = region_hues(regions_g)
disjunct_g = disjunct_pieces(regions_g)
regionmap_g = let fig = Figure(; size=(1800, 2050))
    ax = Axis(
        fig[1, 1];
        title="Geographic regions (rms > 2) and subregions (rms > 1.5)",
        aspect=DataAspect(),
    )
    hidedecorations!(ax)
    draw_regions!(ax, regions_g, hues_g)
    ax2 = Axis(
        fig[2, 1];
        title="Parts of regions apart from the region's main body (full colour)",
        aspect=DataAspect(),
    )
    hidedecorations!(ax2)
    draw_disjunct!(ax2, regions_g, hues_g, disjunct_g)
    region_legend!(fig[3, 1])
    fig
end
regionmap_g
save("figures/Geo SOS regions.png", regionmap_g)

# Climate space: its 22 splits form a continuum of variants, so regions there need a
# tolerance: two bins may still be on opposite sides of up to TOL splits. 6/3 (regions /
# subregions) is the coarsest that reads cleanly; 4/2 gives more regions.
const REGION_TOLERANCES_E = ((6, 3), (4, 2))
regions_e = [
    region_hierarchy(
        res_e,
        birds_e;
        simcut=SIMCUT,
        minoverlap=MINOVERLAP,
        minsize1=5,
        minsize2=3,
        tol1=t1,
        tol2=t2,
        radius=2,
        wrapx=false,
        minpiece=3,
        REGION_STRICT...,
    ) for (t1, t2) in REGION_TOLERANCES_E
]
for (h, t) in zip(regions_e, REGION_TOLERANCES_E)
    println("Climate regions, tolerance $t: ", region_summary(h))
end

# The climate regions in climate space and on the map: each grid cell takes its climate
# bin's region (sitestats ID_env; the few cells without a bin are left out)
bins_g = climate_bins(birds_g, birds_e)
regionmap_e = let fig = Figure(; size=(1800, 2000))
    for (p, (h, t)) in enumerate(zip(regions_e, REGION_TOLERANCES_E))
        hues = region_hues(h)
        axc = Axis(fig[p, 1]; title="climate space, tolerance $t", aspect=DataAspect())
        hidedecorations!(axc)
        draw_regions!(axc, h, hues; lw1=2.0, lw2=0.8, triangles=true)
        axm = Axis(fig[p, 2]; title="the same on the map", aspect=DataAspect())
        hidedecorations!(axm)
        draw_on_map!(axm, birds_g, bins_g, (b, s) -> region_color(h, hues, b, s); borders=h)
    end
    colsize!(fig.layout, 1, Relative(0.22))
    region_legend!(fig[3, 1:2])
    fig
end
regionmap_e
save("figures/Env SOS regions.png", regionmap_e)

# Each climate cluster's consensus split on the map, as the consensus sheets above
climatesplits = let ce = regions_e[1].cons1, ncol = 4
    m = size(ce.split, 2)
    fig = Figure(; size=(ncol * 700, cld(m, ncol) * 380 + 80))
    side = (A=RGBf(0.70, 0.13, 0.13), B=RGBf(0.25, 0.41, 0.88), none=RGBf(0.82, 0.82, 0.82))
    for k in 1:m
        members = replace.(ce.members[k], "Node " => "")
        ax = Axis(
            fig[fldmod1(k, ncol)...];
            title="climate cluster $(ce.labels[k]): " *
                  join(first(members, 4), ", ") *
                  (length(members) > 4 ? ", … ($(length(members)) nodes)" : ""),
            titlesize=11,
            aspect=DataAspect(),
        )
        hidedecorations!(ax)
        color_of(b, _) =
            if ce.split[b, k] != 0
                ce.split[b, k] == 1 ? side.A : side.B
            else
                ce.coverage[b, k] == 0 ? RGBf(1, 1, 1) : side.none
            end
        draw_on_map!(ax, birds_g, bins_g, color_of)
    end
    Legend(
        fig[cld(m, ncol) + 1, 1:ncol],
        [PolyElement(; color=c) for c in side],
        ["A", "B", "unresolved (white: climate not covered)"];
        orientation=:horizontal,
        framevisible=false,
    )
    fig
end
climatesplits
save("figures/Env SOS consensus splits on the map.png", climatesplits)

### ---- Save the results, for consensus_borders.jl ---- ###
const REGIONSFILE = "data/consensus_regions.jld2"
jldsave(
    REGIONSFILE;
    CONS_MINMEMBERS,
    CONS_MINAGREEMENT,
    CONS_MINSOS,
    REGION_STRICT,
    REGION_RADIUS,
    REGION_MINPIECE,
    REGION_TOLERANCES_E,
    cons_g,
    cons_e,
    cons_low_g,
    depths_low_g,
    depths_e,
    regions_g,
    regions_e,
    bins_g,
)
