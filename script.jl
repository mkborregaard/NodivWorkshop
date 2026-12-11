# Node-based analysis of bird diversity, in environmental (birds_e) and geographic
# (birds_g) space. Run preprocess.jl and then create_objects.jl first; this script loads
# the objects, computes and caches the node analysis, and explores the results.
#
# Plotting is Makie: NodivMakie for trees, maps and node panels, GLMakie for interactive
# windows. Run it in the REPL or VS Code; each figure is kept in a variable, so evaluate
# the variable to show it again.

# CairoMakie only for saving vector (PDF) files; GLMakie saves raster formats
using CairoMakie: CairoMakie
using CSV
using DataFrames
using GLM
using GLMakie
using JLD2
using LogExpFunctions
using Nodiv
using NodivMakie
using Phylo
using Shapefile: Shapefile
using SpatialEcology
using Statistics
# Loading a backend activates it, so make sure GLMakie is the one
GLMakie.activate!()

include("functions.jl")
include("regions.jl")  # EXPLORATORY regionalisation, see the section below
include("border_lines.jl")  # EXPLORATORY border lines of the splits, see below
include("joint_borders.jl")  # EXPLORATORY consensus border lines, see below

set_theme!(; colormap=Reverse(:Spectral))

### ---- Load the objects (from create_objects.jl) ---- ###

const OBJECTFILE = "data/objects.jld2"
tree, birds_e, birds_g = load(OBJECTFILE, "tree", "birds_e", "birds_g")

### ---- Heavy step: divergence metrics + SOS for every node, cached to disk ---- ###
# `node_metrics` computes the divergence metrics (GND, RMS-SOS, ...) together with the
# per-cell SOS they are built on. This is the slow part - randomisations over the whole
# tree, and ~18k cells for the geographic scan - so cache it: re-running the script just
# reloads the results and jumps straight to the plotting below.
const CACHEFILE = "data/node_analysis.jld2"
if !isfile(CACHEFILE)
    res_e = node_metrics(birds_e, tree; nsims=200)
    res_g = node_metrics(birds_g, tree; nsims=200)
    jldsave(CACHEFILE; res_e, res_g)
end
# Each a NodeMetrics: nodes (in tree order), gnd, rms, sd, ses, pval, varying and sos
res_e, res_g = load(CACHEFILE, "res_e", "res_g")

const METRIC = :rms  # Alternatives are :pval and :gnd
const THRESHOLD = 2
metric_e = getfield(res_e, METRIC)
metric_g = getfield(res_g, METRIC)

# Minimum number of shared occupied cells for the correlation behind `sos_distances`
# (SOS-pattern similarity, used by the explorers' ordination and the grouping section).
# Below it `sos_distances` pins the pair at distance 1 rather than trusting a correlation
# fit on a handful of cells - which is also what keeps disjoint pairs at the maximum. 3 is
# the smallest overlap where |r| is not trivially 1.
const MINOVERLAP = 3
const SIMCUT = 0.6

### ---- Exploratory plotting (from the cached NodeMetrics; `_e` vs `_g`) ---- ###

richness_e = map_figure(birds_e; title="Environmental: species richness", label="species")
richness_e
# save("figures/Env species richness.png", richness_e)

richness_g = map_figure(
    birds_g;
    title="Geographic: species richness",
    label="species",
    figure=(; size=(1000, 500)),
)
richness_g
save("figures/Geo species richness.png", richness_g)

# Strongly divergent nodes in each space (`METRIC` above `THRESHOLD`)
divergent_e = divergent_nodes(res_e; by=METRIC, threshold=THRESHOLD)
divergent_g = divergent_nodes(res_g; by=METRIC, threshold=THRESHOLD)

# preprocess.jl resolves the tree's few polytomies by a random draw, so the clades of the
# nodes it invented are an artifact of that draw, not something the source tree asserts: a
# high metric on one of them is not evidence about the real phylogeny. As things stand
# only one of the 63 is analysable at all and it is well below `THRESHOLD`, so this warns
# on nothing - it is here to catch a re-run whose draw puts one of them among the
# divergent nodes. See data/clean/invented_nodes.csv and docs/data_migration.md.
invented = Set(
    String(first(split(l, ','))) for
    l in Iterators.drop(eachline("data/clean/invented_nodes.csv"), 1)
)
let suspect_e = intersect(divergent_e, invented), suspect_g = intersect(divergent_g, invented)
    isempty(suspect_e) && isempty(suspect_g) ||
        @warn "divergent nodes that polytomy resolution invented" env = suspect_e geo = suspect_g
end

# The metric of just the divergent nodes mapped onto the tree (markers only at `nodes`:
# a node missing from the Dict would get a transparent fill but still its outline).
# GND is a proportion, so it gets a fixed 0-1 colour range, as plot_gnd used.
metric_tree_e = metric_tree(
    tree,
    res_e;
    metric=METRIC,
    nodes=divergent_e,
    title="Environmental: divergent nodes, $METRIC",
)
metric_tree_e
save("figures/Env divergent nodes treeplot.png", metric_tree_e)
metric_tree_g = metric_tree(
    tree,
    res_g;
    metric=METRIC,
    nodes=divergent_g,
    title="Geographic: divergent nodes, $METRIC",
)
metric_tree_g
save("figures/Geo divergent nodes treeplot.png", metric_tree_g)

# SOS of the most divergent node mapped onto each space (cached SOS, no recompute)
focal_e = argmax(n -> metric_e[n], divergent_e)
sosmap_e = map_figure(
    res_e.sos[focal_e],
    birds_e;
    colormap=:RdYlBu,
    colorrange=(-8, 8),
    empty_color=:lightgray,
    title="Environmental: SOS of $focal_e",
    label="SOS",
)
sosmap_e
save("figures/Env SOS $focal_e.png", sosmap_e)
focal_g = argmax(n -> metric_g[n], divergent_g)
sosmap_g = map_figure(
    res_g.sos[focal_g],
    birds_g;
    colormap=:RdYlBu,
    colorrange=(-8, 8),
    empty_color=:lightgray,
    title="Geographic: SOS of $focal_g",
    label="SOS",
    figure=(; size=(1000, 500)),
)
sosmap_g
save("figures/Geo SOS $focal_g.png", sosmap_g)

# Parent/SOS/children panel for one node (4th arg = cached SOS, no recompute); also
# `explorer_e.panel.node[] = focal` shows it in the explorer
# The deepest split in the songbirds: the suboscines (Tyranni, 1400 species) against the
# oscines (Passeri, 5146). It is the strongest divergence in both spaces - rms 6.03
# environmental (rank 1 of the 1913 analysable nodes) and 4.84 geographic (rank 2) - and
# the migration to the McTavish tree left it essentially untouched (it was 6.02 and 4.84
# in the Jetz tree). Found by MRCA rather than written down: it was "Node 16367" before
# the migration and is "Node 13091" now, because the "Node N" names are numbered by
# data/clean/tree.nwk and every re-run of preprocess.jl renumbers them.
focal = let t = traits(birds_g), fam = f -> first(t.name[t.Family1 .== f])
    getnodename(tree, mrca(tree, [fam("Tyrannidae"), fam("Corvidae")]))
end
panel_e, _ = node_panel(birds_e, tree, focal, res_e)
panel_e
save("figures/Env node panel $focal.png", panel_e)
panel_g, _ = node_panel(birds_g, tree, focal, res_g)
panel_g
save("figures/Geo node panel $focal.png", panel_g)

allnodes = collect(keys(metric_e))
dat = DataFrame(;
    node=allnodes,
    log_g=[log(metric_g[n]) for n in allnodes],  # NB logit or log, depends on metric
    log_e=[log(metric_e[n]) for n in allnodes],
)
dat = filter(row -> isfinite(row.log_g) && isfinite(row.log_e), dat)
dat.resid = dat.log_e .- dat.log_g  # Residual along the env axis from the 1:1 line

metric_scatter = scatter(
    dat.log_g,
    dat.log_e;
    color=dat.resid,
    colormap=:RdBu,
    colorrange=(-1, 1) .* maximum(abs, dat.resid),
    axis=(; xlabel="log geo $METRIC", ylabel="log env $METRIC"),
    inspector_label=(_, i, _) -> "$(dat.node[i])\ngeo: $(round(dat.log_g[i]; digits=3))\nenv: $(round(dat.log_e[i]; digits=3))\nresid: $(round(dat.resid[i]; digits=3))",
)
Colorbar(metric_scatter.figure[1, 2], metric_scatter.plot; label="env residual from 1:1")
ablines!(metric_scatter.axis, 0, 1; color=:red, inspectable=false)  # The 1:1 line
hlines!(metric_scatter.axis, log(2); linestyle=:dot, color=:black, inspectable=false)
vlines!(metric_scatter.axis, log(2); linestyle=:dot, color=:black, inspectable=false)
DataInspector(metric_scatter)  # hover shows the node name
metric_scatter
save("figures/Env vs geo $METRIC.png", metric_scatter)

rms_fit = lm(@formula(log_e ~ log_g), dat)

occupied_of = clade_richness(birds_e, tree)
occupied_e = Dict(node => count(>(0), occupied_of(node)) for node in allnodes)
occupied_hist = hist(
    collect(values(occupied_e)); axis=(; xlabel="occupied env sites", ylabel="nodes")
)
occupied_hist
save("figures/Env occupied sites histogram.png", occupied_hist)

occupied_tree = let
    fig, ax, p = treeplot(
        tree;
        treetype=:fan,
        nodecolor=occupied_e,
        showtips=false,
        markersize=5,
        figure=(; size=(800, 700)),
    )
    Colorbar(fig[1, 2], p; label="occupied env sites")
    fig
end
occupied_tree
save("figures/Env occupied sites treeplot.png", occupied_tree)

occupied_scatter = scatter(
    [occupied_e[n] for n in allnodes],
    [metric_e[n] for n in allnodes];
    axis=(; xlabel="occupied env sites", ylabel="env $METRIC"),
)
occupied_scatter
save("figures/Env $METRIC vs occupied sites.png", occupied_scatter)

nspecies_g = Dict(node => length(nodespecies(tree, node)) for node in allnodes)
nspecies_scatter = scatter(
    [log(nspecies_g[n]) for n in allnodes],
    [metric_g[n] for n in allnodes];
    axis=(; xlabel="log number of species in clade", ylabel="geo $METRIC"),
)
nspecies_scatter
save("figures/Geo $METRIC vs clade species.png", nspecies_scatter)

### ---- Grouping divergent nodes by SOS-pattern similarity ---- ###
# Complete-linkage clustering of each space's divergent nodes, cut at |r| >= SIMCUT: every
# pair of nodes in a cluster has SOS maps correlated at |r| >= SIMCUT, every node is in
# exactly one cluster, and a node with no such partner is on its own. Distances come from
# `sos_distances` in Nodiv: sqrt(1 - r^2) with r over the cells where both SOS maps are
# defined, with the minimum-overlap floor `MINOVERLAP` (`sos_similarity` turns it back
# into |r|). `method=:cosine` would compare the maps over the union of their cells instead,
# counting cells without an SOS as 0; see the design doc. The two spaces' |r| are NOT compared
# (environmental space has ~500 PC bins, geographic ~18k cells). See
# docs/sos_pattern_grouping_design.md for why the number of clusters is not chosen from
# the data.
D_g = sos_distances(res_g, divergent_g; minoverlap=MINOVERLAP)
D_e = sos_distances(res_e, divergent_e; minoverlap=MINOVERLAP)
clusters_g = sos_clusters(D_g, divergent_g; simcut=SIMCUT)
clusters_e = sos_clusters(D_e, divergent_e; simcut=SIMCUT)
display(clusters_g)
display(clusters_e)

# The divergent nodes ordinated by SOS-pattern similarity (classical MDS of the distances
# above, `sos_ordination` in Nodiv), numbered and coloured by their cluster (grey: on its
# own). A 2-D projection, so its distances are approximate; the clusters come from the full
# distances.
function sos_mds_scatter(D, nodes, clusters, title)
    return ordinationplot(
        sos_ordination(D, nodes);
        nodelabels=true,
        nodecolor=cluster_nodecolors(clusters),
        axis=(; title),
    ).figure
end
mds_g = sos_mds_scatter(
    D_g, divergent_g, clusters_g, "Geographic: SOS-pattern similarity"
)
mds_g
save("figures/Geo SOS-pattern similarity.png", mds_g)
mds_e = sos_mds_scatter(
    D_e, divergent_e, clusters_e, "Environmental: SOS-pattern similarity"
)
mds_e
save("figures/Env SOS-pattern similarity.png", mds_e)

# Clusters mapped back onto the phylogeny
tree_clusters_g = cluster_tree(
    tree, clusters_g; title="Geographic: SOS clusters on the phylogeny"
)
tree_clusters_g
save("figures/Geo SOS clusters on the phylogeny.png", tree_clusters_g)
tree_clusters_e = cluster_tree(
    tree, clusters_e; title="Environmental: SOS clusters on the phylogeny"
)
tree_clusters_e
save("figures/Env SOS clusters on the phylogeny.png", tree_clusters_e)

# The |r| of every pair in dendrogram order, clusters outlined with the numbers and colours
# of the tree above
heat_g = sos_cluster_heatmap(clusters_g; title="Geographic: SOS clusters")
heat_g
save("figures/Geo SOS clusters.png", heat_g)
heat_e = sos_cluster_heatmap(clusters_e; title="Environmental: SOS clusters")
heat_e
save("figures/Env SOS clusters.png", heat_e)

# The ages of the clustered nodes: one line per SOS cluster (of more than one node) of the
# divergent nodes above the lower cutoff LOWTHRESHOLD, which takes in the rms > THRESHOLD
# nodes as well. The clusters are sorted by their oldest node, oldest at the top.
const LOWTHRESHOLD = 1.5
lowdivergent_g = divergent_nodes(res_g; by=METRIC, threshold=LOWTHRESHOLD)
lowdivergent_e = divergent_nodes(res_e; by=METRIC, threshold=LOWTHRESHOLD)
lowclusters_g = sos_clusters(
    sos_distances(res_g, lowdivergent_g; minoverlap=MINOVERLAP),
    lowdivergent_g;
    simcut=SIMCUT,
)
lowclusters_e = sos_clusters(
    sos_distances(res_e, lowdivergent_e; minoverlap=MINOVERLAP),
    lowdivergent_e;
    simcut=SIMCUT,
)
function cluster_ages(lowclusters, metric, title)
    return cluster_age_figure(
        cluster_age_rows(tree, lowclusters, metric); title, xlabel="node age (Myr)"
    )
end
cluster_ages_g = cluster_ages(
    lowclusters_g, metric_g, "Geographic: $METRIC > $LOWTHRESHOLD SOS clusters by node age"
)
cluster_ages_g
save("figures/Geo SOS clusters by node age.png", cluster_ages_g)
cluster_ages_e = cluster_ages(
    lowclusters_e,
    metric_e,
    "Environmental: $METRIC > $LOWTHRESHOLD SOS clusters by node age",
)
cluster_ages_e
save("figures/Env SOS clusters by node age.png", cluster_ages_e)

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
    cons_g, birds_g, "Geographic: consensus SOS split per cluster"; ncol=2, panel=(800, 420)
)
consensus_g
save("figures/Geo SOS consensus splits.png", consensus_g)
consensus_e = consensus_sheet(
    cons_e,
    birds_e,
    "Environmental: consensus SOS split per cluster";
    ncol=5,
    panel=(360, 320),
)
consensus_e
save("figures/Env SOS consensus splits.png", consensus_e)

### ---- Mean consensus SOS per cluster, and the clusters' place in the tree ---- ###
# EXPLORATORY (needs `sos_consensus`, as above). The consensus SOS itself rather than its
# sign: the mean of the oriented members' SOS, on one colour scale for all clusters of a
# space, clipped at the 98th percentile of |mean|. A cell seen by fewer than
# CONS_MINMEMBERS members is grey, as its "mean" would be one node's SOS. Geography also at
# rms > LOWTHRESHOLD, the level of the subregions below; climate only at rms > 2, as it
# has many more clusters at the lower cut.
cons_low_g = sos_consensus(res_g, lowclusters_g; consensus_options...)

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
# EXPLORATORY (regions.jl; needs the sos-consensus branch of Nodiv). The consensus splits
# of the clusters are stacked: regions come from the splits of the clusters at rms > 2,
# subregions inside each region from those at rms > 1.5. Each cell is scored against the
# regions within REGION_RADIUS grid steps by how many splits it shares their side of: one
# best region places it clearly, a tie of two makes it a transition between those
# neighbours, and the rest is undecided. Strict thresholds for the splits, so cells with a
# weak or contested consensus have no say. See "Regionalisation from the consensus splits"
# in docs/sos_pattern_grouping_design.md.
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

### ---- Border lines between the sides of the consensus splits ---- ###
# EXPLORATORY (border_lines.jl; needs the sos-consensus branch of Nodiv). An alternative to
# classifying cells: the border between side A and side B of each geographic split, as a
# smooth line over the map. It is the zero contour of the distance to the nearest A cell
# minus the distance to the nearest B cell, measured on the sphere, so it runs through the
# middle of a band of unresolved cells, and through the middle of the sea between sides on
# different continents (also across the date line). It is drawn only where it lies between
# the two sides (BORDER_MAXDETOUR) and does not reach across land the split doesn't cover
# (BORDER_MAXLAND km); water is crossed whatever its width. The splits are the strict ones
# of the regionalisation above. See "Border lines between the sides of a split" in
# docs/sos_pattern_grouping_design.md.
const BORDER_SMOOTH = 2        # Gaussian smoothing of the distance field, grid cells
const BORDER_MINPIECE = 10     # smaller pieces of a side are specks, left out
const BORDER_MAXDETOUR = 1.15  # ~120 degrees between the directions to A and B
const BORDER_MAXLAND = 2000    # km of land the split doesn't cover a gap may cross
border_options = (;
    smooth=BORDER_SMOOTH,
    minpiece=BORDER_MINPIECE,
    maxdetour=BORDER_MAXDETOUR,
    maxland=BORDER_MAXLAND,
)
borders2_g = border_lines(regions_g.cons1, birds_g; border_options...)
borders15_g = border_lines(regions_g.cons2, birds_g; border_options...)

# One map per split, with its border
bordersheet2_g = border_sheet(
    regions_g.cons1,
    borders2_g,
    birds_g,
    "Geographic: borders of the consensus splits, clusters at rms > 2";
    ncol=2,
    panel=(800, 420),
)
bordersheet2_g
save("figures/Geo SOS border lines rms 2.png", bordersheet2_g)
bordersheet15_g = border_sheet(
    regions_g.cons2,
    borders15_g,
    birds_g,
    "Geographic: borders of the consensus splits, clusters at rms > 1.5";
    ncol=3,
    panel=(700, 380),
)
bordersheet15_g
save("figures/Geo SOS border lines rms 1.5.png", bordersheet15_g)

# All borders on one map: thick for the clusters at rms > 2, thin for those at rms > 1.5
# that do not repeat one of them (at least 75% of the line within 300 km of it)
new15_g, _ = new_splits(borders15_g, borders2_g)
bordermap_g = border_overlay(
    [
        (; name="2", cons=regions_g.cons1, lines=borders2_g, keep=nothing, linewidth=3.5),
        (;
            name="1.5", cons=regions_g.cons2, lines=borders15_g, keep=new15_g, linewidth=1.5
        ),
    ],
    birds_g;
    title="Geographic: borders of the consensus SOS splits (labels: rms cutoff·cluster)",
)
bordermap_g
save("figures/Geo SOS border lines.png", bordermap_g)

# EXPLORATORY (joint_borders.jl): consensus border lines. The borders of all the splits of
# the overlay, placed jointly so that lines closer than a merge distance become one line:
# each split's border is free to move off its own midline, at a cost that grows with the
# area put on the wrong side, and a stretch shared by several splits is paid for once.
# Lines merge more readily over open water, where a sea gap says little about where a
# border lies. The width of a line is the number of splits with their border there. See
# "Consensus border lines found jointly" in docs/sos_pattern_grouping_design.md. The
# solve takes a few minutes.
const JOINT_MERGE_LAND = 250    # km: lines closer than this on land merge
const JOINT_MERGE_WATER = 2000  # km: the same over open water
joint_splits_g = [
    [
        (; cons=regions_g.cons1, k, name="2·$k") for
        k in eachindex(borders2_g) if !isnothing(borders2_g[k]) && !isempty(borders2_g[k])
    ]
    [
        (; cons=regions_g.cons2, k, name="1.5·$k") for
        k in eachindex(borders15_g) if new15_g[k]
    ]
]
joint_g = joint_border_problem(joint_splits_g, birds_g; border_options...)
joint_labels_g = joint_border_labels(
    joint_g; merge_land=JOINT_MERGE_LAND, merge_water=JOINT_MERGE_WATER
)
joint_lines_g = joint_border_lines(joint_g, joint_labels_g)
# The land drawn with its coastline: Natural Earth 1:50m land (v4.1.0, public domain)
const LANDFILE = "data/naturalearth/ne_50m_land.shp"
land_g = land_polygons(LANDFILE, birds_g)
jointmap_g, = joint_border_map(
    joint_g,
    joint_lines_g,
    birds_g;
    coast=land_g,
    title="Geographic: consensus borders of the SOS splits (lines closer than $(JOINT_MERGE_LAND) km on land, $(JOINT_MERGE_WATER) km at sea merged)",
)
jointmap_g
save("figures/Geo SOS consensus border lines.png", jointmap_g)

### ---- The node explorers ---- ###

# The interactive entry point: the fan tree with the divergent nodes marked, next to the
# SOS map and the two child clades' maps, and an ordination of the divergent nodes by
# SOS-pattern similarity, coloured by their SOS cluster above (grey: on its own). The
# ordination is a 2-D projection for browsing, so its distances are approximate; the
# clusters come from the full distances. Each opens on its space's most divergent node
# (focal_e, focal_g above). Click a node or a branch on the tree, or a point in the
# ordination, to show that node; hover for labels. The Birds of the World images in
# bow_images/ are private and not in the repo: they are used only if that folder is there.
const IMAGEDIR = "bow_images/workshop_species"
explorer_options = (;
    metric=METRIC,
    images=isdir(IMAGEDIR) ? IMAGEDIR : nothing,
    imageoptions=(; whitebackground=true),
    ordinationkw=(; minoverlap=MINOVERLAP),
)
explorer_fig_e, explorer_e = node_explorer(
    birds_e, tree, res_e; nodes=divergent_e, explorer_options...
)
explorer_fig_g, explorer_g = node_explorer(
    birds_g, tree, res_g; node=focal, nodes=divergent_g, explorer_options...
)

# Link the two: a node picked in one space is shown in the other too, if it has an SOS there
link_explorers!(tree, explorer_e, explorer_g)

for (explorer, birds, clusters) in
    ((explorer_e, birds_e, clusters_e), (explorer_g, birds_g, clusters_g))
    taxa_hover!(explorer, birds, tree)
    taxa_image_hover!(explorer, birds)
    color_by_clusters!(explorer, clusters)
end

# Each explorer in its own window (NODIVWORKSHOP_WINDOWS=false skips this, e.g. headless)
const SHOW_WINDOWS = isinteractive() && get(ENV, "NODIVWORKSHOP_WINDOWS", "true") != "false"
if SHOW_WINDOWS
    display(GLMakie.Screen(), explorer_fig_e)
    display(GLMakie.Screen(), explorer_fig_g)
end

### ---- Two node-level views of each space's divergent nodes ---- ###

# Fan tree showing ONLY the divergent nodes, each labelled with its name in a small pale box
# so it stays readable over the branches; the rest of the tree is a plain grey skeleton. The
# boxes will overlap if packed too tightly, so widen the figure size (or drop
# `nodelabelsize`) until they clear; the redundant "Node " is dropped so the boxes stay
# small.
function labelled_tree(nodes, title)
    return treeplot(
        tree;
        treetype=:fan,
        showtips=false,
        branchcolor=:gray75,
        nodelabels=Dict(n => replace(n, "Node " => "") for n in nodes),
        nodelabelbackground=(:lightyellow, 0.85),
        nodelabelsize=11,
        nodelabelalign=(:center, :center),
        nodelabeloffset=(0, 0),
        axis=(; title),
        figure=(; size=(1600, 1600)),
    ).figure
end
divergent_tree_g = labelled_tree(divergent_g, "Geographic: divergent nodes")
save("figures/Geo divergent nodes labelled.png", divergent_tree_g)
divergent_tree_e = labelled_tree(divergent_e, "Environmental: divergent nodes")
save("figures/Env divergent nodes labelled.png", divergent_tree_e)
# node_panel_pdf(
#     birds_g, tree, divergent_g, res_g, "figures/divergent_node_panels_geo.pdf";
#     backend=CairoMakie,
# )
# node_panel_pdf(
#     birds_e, tree, divergent_e, res_e, "figures/divergent_node_panels_env.pdf";
#     backend=CairoMakie,
# )
