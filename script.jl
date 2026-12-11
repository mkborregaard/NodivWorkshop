# Node-based analysis of bird diversity, in environmental (birds_e) and geographic
# (birds_g) space. Run preprocess.jl and then create_objects.jl first; this script loads
# the objects, computes and caches the node analysis, and explores the results.
#
# Plotting is Makie: NodivMakie for trees, maps and node panels, GLMakie for interactive
# windows. Run it in the REPL or VS Code; each figure is kept in a variable, so evaluate
# the variable to show it again.

# CairoMakie only for saving vector (PDF) files; GLMakie saves raster formats
using CairoMakie: CairoMakie
using DataFrames
using GLM
using GLMakie
using JLD2
using LogExpFunctions
using Nodiv
using NodivMakie
using Phylo
using SpatialEcology
using Statistics
# Loading a backend activates it, so make sure GLMakie is the one
GLMakie.activate!()

include("functions.jl")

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
# The lower cut, the level of the consensus SOS maps and subregions. The basic figures of
# the divergent nodes and their SOS clusters are made at both cuts, LEVELS, each marked with
# its cut in the title and the file name ("... rms 2.png", "... rms 1.5.png"); the
# explorers and the trait script use THRESHOLD.
const LOWTHRESHOLD = 1.5
const LEVELS = (THRESHOLD, LOWTHRESHOLD)
metric_e = getfield(res_e, METRIC)
metric_g = getfield(res_g, METRIC)

# Minimum number of shared occupied cells for the correlation behind `sos_distances`
# (SOS-pattern similarity, used by the explorers' ordination and the grouping section).
# Below it `sos_distances` pins the pair at distance 1 rather than trusting a correlation
# fit on a handful of cells - which is also what keeps disjoint pairs at the maximum. 3 is
# the smallest overlap where |r| is not trivially 1.
const MINOVERLAP = 3
const SIMCUT = 0.6

# For the figures made at each of LEVELS, kept in Dicts of cut => figure: the cut for a
# title ("rms > 1.5"), and saving every figure of such a Dict as "<name> rms <cut>.png"
above(t) = "$METRIC > $t"
save_levels(name, figs) = foreach(((t, fig),) -> save("$name $METRIC $t.png", fig), figs)
# A figure side that grows with the number `n` of nodes or clusters, so that the many more
# of the lower cut fit: `base` pixels up to `n0` of them, and `per` more for each further one
grow(n, base, n0, per) = base + per * max(0, n - n0)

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

# Strongly divergent nodes in each space (`METRIC` above `THRESHOLD`), and above the lower
# cut LOWTHRESHOLD (which takes in the former); both by cut, for the figures at each
divergent_e = divergent_nodes(res_e; by=METRIC, threshold=THRESHOLD)
divergent_g = divergent_nodes(res_g; by=METRIC, threshold=THRESHOLD)
lowdivergent_e = divergent_nodes(res_e; by=METRIC, threshold=LOWTHRESHOLD)
lowdivergent_g = divergent_nodes(res_g; by=METRIC, threshold=LOWTHRESHOLD)
divergent_at_e = Dict(THRESHOLD => divergent_e, LOWTHRESHOLD => lowdivergent_e)
divergent_at_g = Dict(THRESHOLD => divergent_g, LOWTHRESHOLD => lowdivergent_g)

# preprocess.jl resolves the tree's few polytomies by a random draw, so the clades of the
# nodes it invented are an artifact of that draw, not something the source tree asserts: a
# high metric on one of them is not evidence about the real phylogeny. As things stand
# only one of the 63 is analysable at all and it is well below `LOWTHRESHOLD`, so this
# warns on nothing - it is here to catch a re-run whose draw puts one of them among the
# divergent nodes. See data/clean/invented_nodes.csv and docs/data_migration.md.
invented = Set(
    String(first(split(l, ','))) for
    l in Iterators.drop(eachline("data/clean/invented_nodes.csv"), 1)
)
let env = intersect(lowdivergent_e, invented), geo = intersect(lowdivergent_g, invented)
    isempty(env) && isempty(geo) ||
        @warn "divergent nodes that polytomy resolution invented" env geo
end

# The metric of just the divergent nodes mapped onto the tree (markers only at `nodes`:
# a node missing from the Dict would get a transparent fill but still its outline).
# GND is a proportion, so it gets a fixed 0-1 colour range, as plot_gnd used.
metric_tree_e = Dict(
    t => metric_tree(
        tree,
        res_e;
        metric=METRIC,
        nodes=divergent_at_e[t],
        title="Environmental: divergent nodes ($(above(t))), $METRIC",
    ) for t in LEVELS
)
metric_tree_e[THRESHOLD]
save_levels("figures/Env divergent nodes treeplot", metric_tree_e)
metric_tree_g = Dict(
    t => metric_tree(
        tree,
        res_g;
        metric=METRIC,
        nodes=divergent_at_g[t],
        title="Geographic: divergent nodes ($(above(t))), $METRIC",
    ) for t in LEVELS
)
metric_tree_g[THRESHOLD]
save_levels("figures/Geo divergent nodes treeplot", metric_tree_g)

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
    inspector_label=(_, i, _) ->
        "$(dat.node[i])\ngeo: $(round(dat.log_g[i]; digits=3))\nenv: $(round(dat.log_e[i]; digits=3))\nresid: $(round(dat.resid[i]; digits=3))",
)
Colorbar(metric_scatter.figure[1, 2], metric_scatter.plot; label="env residual from 1:1")
ablines!(metric_scatter.axis, 0, 1; color=:red, inspectable=false)  # The 1:1 line
# The two cuts: dotted at THRESHOLD, dashed at LOWTHRESHOLD
for (t, linestyle) in zip(LEVELS, (:dot, :dash))
    hlines!(metric_scatter.axis, log(t); linestyle, color=:black, inspectable=false)
    vlines!(metric_scatter.axis, log(t); linestyle, color=:black, inspectable=false)
end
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
#
# Done at both cuts, LEVELS: Dicts of cut => distances and clusters. The cluster numbers
# (and so the colours) are those of their cut, so a cluster's number at rms > 2 is not its
# number at rms > 1.5; the consensus maps of consensus_regions.jl number the clusters as
# here. The names without a suffix (`D_g`, `clusters_g`) are at THRESHOLD, the `low` ones
# at LOWTHRESHOLD.
D_at_g = Dict(
    t => sos_distances(res_g, divergent_at_g[t]; minoverlap=MINOVERLAP) for t in LEVELS
)
D_at_e = Dict(
    t => sos_distances(res_e, divergent_at_e[t]; minoverlap=MINOVERLAP) for t in LEVELS
)
clusters_at_g = Dict(
    t => sos_clusters(D_at_g[t], divergent_at_g[t]; simcut=SIMCUT) for t in LEVELS
)
clusters_at_e = Dict(
    t => sos_clusters(D_at_e[t], divergent_at_e[t]; simcut=SIMCUT) for t in LEVELS
)
D_g, D_e = D_at_g[THRESHOLD], D_at_e[THRESHOLD]
clusters_g, clusters_e = clusters_at_g[THRESHOLD], clusters_at_e[THRESHOLD]
lowclusters_g, lowclusters_e = clusters_at_g[LOWTHRESHOLD], clusters_at_e[LOWTHRESHOLD]
display(clusters_g)
display(clusters_e)

# The divergent nodes ordinated by SOS-pattern similarity (classical MDS of the distances
# above, `sos_ordination` in Nodiv), numbered and coloured by their cluster (grey: on its
# own). A 2-D projection, so its distances are approximate; the clusters come from the full
# distances.
function sos_mds_scatter(D, nodes, clusters, title)
    n = length(nodes)
    return ordinationplot(
        sos_ordination(D, nodes);
        nodelabels=true,
        nodecolor=cluster_nodecolors(clusters),
        axis=(; title),
        figure=(; size=(grow(n, 600, 40, 4), grow(n, 450, 40, 3))),
    ).figure
end
mds_g = Dict(
    t => sos_mds_scatter(
        D_at_g[t],
        divergent_at_g[t],
        clusters_at_g[t],
        "Geographic: SOS-pattern similarity, $(above(t))",
    ) for t in LEVELS
)
mds_g[THRESHOLD]
save_levels("figures/Geo SOS-pattern similarity", mds_g)
mds_e = Dict(
    t => sos_mds_scatter(
        D_at_e[t],
        divergent_at_e[t],
        clusters_at_e[t],
        "Environmental: SOS-pattern similarity, $(above(t))",
    ) for t in LEVELS
)
mds_e[THRESHOLD]
save_levels("figures/Env SOS-pattern similarity", mds_e)

# Clusters mapped back onto the phylogeny
tree_clusters_g = Dict(
    t => cluster_tree(
        tree,
        clusters_at_g[t];
        title="Geographic: SOS clusters on the phylogeny, $(above(t))",
        figure=(; size=(900, grow(length(clusters_at_g[t].labels), 800, 30, 24))),
    ) for t in LEVELS
)
tree_clusters_g[THRESHOLD]
save_levels("figures/Geo SOS clusters on the phylogeny", tree_clusters_g)
tree_clusters_e = Dict(
    t => cluster_tree(
        tree,
        clusters_at_e[t];
        title="Environmental: SOS clusters on the phylogeny, $(above(t))",
        figure=(; size=(900, grow(length(clusters_at_e[t].labels), 800, 30, 24))),
    ) for t in LEVELS
)
tree_clusters_e[THRESHOLD]
save_levels("figures/Env SOS clusters on the phylogeny", tree_clusters_e)

# The |r| of every pair in dendrogram order, clusters outlined with the numbers and colours
# of the tree above
heatmap_size(clusters) =
    let n = length(clusters.nodes)
        (grow(n, 1300, 100, 10), grow(n, 1150, 100, 10))
    end
heat_g = Dict(
    t => sos_cluster_heatmap(
        clusters_at_g[t];
        title="Geographic: SOS clusters, $(above(t))",
        figure=(; size=heatmap_size(clusters_at_g[t])),
    ) for t in LEVELS
)
heat_g[THRESHOLD]
save_levels("figures/Geo SOS clusters", heat_g)
heat_e = Dict(
    t => sos_cluster_heatmap(
        clusters_at_e[t];
        title="Environmental: SOS clusters, $(above(t))",
        figure=(; size=heatmap_size(clusters_at_e[t])),
    ) for t in LEVELS
)
heat_e[THRESHOLD]
save_levels("figures/Env SOS clusters", heat_e)

# The ages of the clustered nodes: one line per SOS cluster (of more than one node), sorted
# by their oldest node, oldest at the top
function cluster_ages(clusters, metric, title)
    return cluster_age_figure(
        cluster_age_rows(tree, clusters, metric); title, xlabel="node age (Myr)"
    )
end
cluster_ages_g = Dict(
    t => cluster_ages(
        clusters_at_g[t], metric_g, "Geographic: $(above(t)) SOS clusters by node age"
    ) for t in LEVELS
)
cluster_ages_g[LOWTHRESHOLD]
save_levels("figures/Geo SOS clusters by node age", cluster_ages_g)
cluster_ages_e = Dict(
    t => cluster_ages(
        clusters_at_e[t],
        metric_e,
        "Environmental: $(above(t)) SOS clusters by node age",
    ) for t in LEVELS
)
cluster_ages_e[LOWTHRESHOLD]
save_levels("figures/Env SOS clusters by node age", cluster_ages_e)

### ---- Save the derived objects, for the consensus regions and border lines ---- ###
# consensus_regions.jl and consensus_borders.jl start from these, so they don't need this
# script in the session. Rerun this block whenever the settings or the clusters above
# change; the settings are saved with the objects they made.
const SCRIPTFILE = "data/script_results.jld2"
jldsave(
    SCRIPTFILE;
    METRIC,
    THRESHOLD,
    LOWTHRESHOLD,
    MINOVERLAP,
    SIMCUT,
    allnodes,
    occupied_e,
    nspecies_g,
    divergent_e,
    divergent_g,
    D_e,
    D_g,
    clusters_e,
    clusters_g,
    lowdivergent_e,
    lowdivergent_g,
    lowclusters_e,
    lowclusters_g,
)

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
# boxes will overlap if packed too tightly, so the figure grows with the number of nodes
# (widen it further, or drop `nodelabelsize`, if they still do); the redundant "Node " is dropped so the boxes stay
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
        figure=(; size=(1, 1) .* grow(length(nodes), 1600, 110, 8)),
    ).figure
end
divergent_tree_g = Dict(
    t => labelled_tree(divergent_at_g[t], "Geographic: divergent nodes, $(above(t))") for
    t in LEVELS
)
save_levels("figures/Geo divergent nodes labelled", divergent_tree_g)
divergent_tree_e = Dict(
    t => labelled_tree(divergent_at_e[t], "Environmental: divergent nodes, $(above(t))") for
    t in LEVELS
)
save_levels("figures/Env divergent nodes labelled", divergent_tree_e)
# node_panel_pdf(
#     birds_g, tree, divergent_g, res_g, "figures/divergent_node_panels_geo.pdf";
#     backend=CairoMakie,
# )
# node_panel_pdf(
#     birds_e, tree, divergent_e, res_e, "figures/divergent_node_panels_env.pdf";
#     backend=CairoMakie,
# )
