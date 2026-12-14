# The traits of the clades in the node analysis: a PCA of the AVONET morphometrics, a node
# explorer that shows each node's two child clades in trait space, and the overlap of the
# child clades in trait space against the divergence metrics. Loads the objects from
# create_objects.jl and the cached node analysis from script.jl; like script.jl, it is
# worked through interactively.

using DataFrames
using GLM
using GLMakie
using JLD2
using MultivariateStats
using Nodiv
using NodivMakie
using Phylo
using SpatialEcology
using Statistics
using StatsFuns

include("functions.jl")
include("traitfunctions.jl")

set_theme!(; colormap=Reverse(:Spectral))

### ---- Load the objects and the node analysis ---- ###

# data/objects.jld2 is written by create_objects.jl, data/node_analysis_nodiv0.4.jld2 by script.jl
const OBJECTFILE = "data/objects.jld2"
const CACHEFILE = "data/node_analysis_nodiv0.4.jld2"
tree, birds_e, birds_g, trait_pca = load(
    OBJECTFILE, "tree", "birds_e", "birds_g", "trait_pca"
)
res_e, res_g = load(CACHEFILE, "res_e", "res_g")

# The same metric and divergent nodes as in script.jl
const METRIC = :rms
const THRESHOLD = 2
metric_e = getfield(res_e, METRIC)
metric_g = getfield(res_g, METRIC)
divergent_e = divergent_nodes(res_e; by=METRIC, threshold=THRESHOLD)
divergent_g = divergent_nodes(res_g; by=METRIC, threshold=THRESHOLD)
allnodes = collect(keys(metric_e))

### ---- Traits: the supplied PCA of the AVONET morphometrics ---- ###

# The axes (pca1 ... pca9) are already on both assemblages: create_objects.jl joins them
# on from data/clean/trait_pca_scores.csv, which preprocess.jl takes from the raw data.
# They are fit on nine non-redundant morphometrics; see docs/data_migration.md.
pca_explained = trait_pca.proportion

### ---- Clade overlap in environmental space (KDE) ---- ###

geo_nodes = collect(keys(metric_g))
env_overlap = site_overlaps(tree, birds_e, geo_nodes)
env_overlap_values = [env_overlap[n] for n in geo_nodes]

### ---- Trait overlap (TPD) and the trait explorer ---- ###

# The two PCA axes of trait space are TRAIT_PCS, set in traitfunctions.jl
trait_pts = trait_points(birds_g, (Symbol("pca$i") for i in TRAIT_PCS)...)
trait_overlap = trait_overlaps(tree, trait_pts, allnodes)

const DIVERGENCE_THRESHOLD = 1.5
const OVERLAP_THRESHOLD = 0.2
trait_divergence = divergence_classes(
    metric_g,
    metric_e,
    trait_overlap;
    threshold=DIVERGENCE_THRESHOLD,
    overlap_threshold=OVERLAP_THRESHOLD,
)
divergence_label =
    "divergent in ($METRIC > $DIVERGENCE_THRESHOLD, trait overlap < $OVERLAP_THRESHOLD)"

# The species images, as in script.jl's explorers, only if that folder is there
const IMAGEDIR = "bow_images/workshop_species"
trait_fig, trait_explorer_tree = trait_explorer(
    tree,
    filter(p -> last(p) > 1, trait_divergence),
    metric_g,
    (birds_g, res_g),
    (birds_e, res_e),
    pca_explained,
    trait_overlap;
    metric=METRIC,
    pcs=TRAIT_PCS,
    env_overlap,
    classes=DIVERGENCE_CLASSES,
    classlabel=divergence_label,
    images=isdir(IMAGEDIR) ? IMAGEDIR : nothing,
    imageoptions=(; whitebackground=true),
)
taxa_hover!(trait_explorer_tree, birds_g, tree)
taxa_image_hover!(trait_explorer_tree, birds_g)

# The explorer in its own window (NODIVWORKSHOP_WINDOWS=false skips this, e.g. headless)
const SHOW_WINDOWS = isinteractive() && get(ENV, "NODIVWORKSHOP_WINDOWS", "true") != "false"
if SHOW_WINDOWS
    display(GLMakie.Screen(), trait_fig)
end

overlap_dat = DataFrame(;
    overlap=[trait_overlap[n] for n in allnodes],
    log_g=[log(metric_g[n]) for n in allnodes],
    log_e=[log(metric_e[n]) for n in allnodes],
)
overlap_dat = filter(row -> all(isfinite, row), overlap_dat)
overlap_fit_g = lm(@formula(log_g ~ overlap), overlap_dat)
overlap_fit_e = lm(@formula(log_e ~ overlap), overlap_dat)

overlap_scatter = let fig = Figure(; size=(1100, 500))
    panels = (
        (:log_g, overlap_fit_g, "Geographic: trait overlap and $METRIC"),
        (:log_e, overlap_fit_e, "Environmental: trait overlap and $METRIC"),
    )
    for (col, (y, lmfit, title)) in enumerate(panels)
        xlabel = "TPD overlap (pca$(TRAIT_PCS[1])-$(TRAIT_PCS[2]))"
        ax = Axis(fig[1, col]; title, xlabel, ylabel="log $METRIC")
        scatter!(ax, overlap_dat.overlap, overlap_dat[!, y]; markersize=5)
        ablines!(ax, coef(lmfit)...; color=:red)
    end
    fig
end
# save("figures/Trait overlap vs $METRIC.png", overlap_scatter)

overlap_env_trait = let fig = Figure(; size=(600, 550))
    nodes = [n for n in geo_nodes if isfinite(env_overlap[n]) && isfinite(trait_overlap[n])]
    ax = Axis(
        fig[1, 1];
        title="Environmental: KDE overlap against trait overlap",
        xlabel="Trait TPD overlap (pca$(TRAIT_PCS[1])-$(TRAIT_PCS[2]))",
        ylabel="Env KDE overlap",
    )
    x = [trait_overlap[n] for n in nodes]
    y = [env_overlap[n] for n in nodes]
    scatter!(ax, x, y; markersize=5)
    fig
end
# save("figures/Env overlap vs trait overlap.png", overlap_env_trait)

overlap_geo_env = let fig = Figure(; size=(700, 550))
    nodes = [
        n for n in geo_nodes if
        isfinite(env_overlap[n]) && isfinite(trait_overlap[n]) && isfinite(log(metric_g[n]))
    ]
    ax = Axis(
        fig[1, 1];
        title="Geographic: $METRIC against env KDE overlap",
        xlabel="Env KDE overlap",
        ylabel="log $METRIC",
    )
    x = [env_overlap[n] for n in nodes]
    y = [log(metric_g[n]) for n in nodes]
    color = [trait_overlap[n] for n in nodes]
    sc = scatter!(ax, x, y; color, markersize=5)
    Colorbar(fig[1, 2], sc; label="Trait TPD overlap (pca$(TRAIT_PCS[1])-$(TRAIT_PCS[2]))")
    fig
end
# save("figures/Geo $METRIC vs env overlap.png", overlap_geo_env)

divergence_ages = node_ages(tree, allnodes)
function divergence_through_time!(ax, classes; proportion=false)
    if proportion
        all_ages = sort([divergence_ages[n] for n in keys(classes)]; rev=true)
        stairs!(
            ax,
            [all_ages; 0],
            [eachindex(all_ages); length(all_ages)] ./ length(all_ages);
            step=:post,
            color=:gray50,
            linestyle=:dash,
            label="all nodes ($(length(all_ages)))",
        )
    end
    for (k, (label, color)) in enumerate(DIVERGENCE_CLASSES)
        k == 1 && continue
        ages = sort([divergence_ages[n] for (n, c) in classes if c == k]; rev=true)
        isempty(ages) && continue
        counts = [eachindex(ages); length(ages)]
        stairs!(
            ax,
            [ages; 0],
            proportion ? counts ./ length(ages) : counts;
            step=:post,
            color,
            linewidth=2,
            label="$label ($(length(ages)))",
        )
    end
    return ax
end

divergence_time = let fig = Figure(; size=(1200, 850))
    for (row, threshold) in enumerate((DIVERGENCE_THRESHOLD, THRESHOLD))
        classes = divergence_classes(
            metric_g,
            metric_e,
            trait_overlap;
            threshold,
            overlap_threshold=OVERLAP_THRESHOLD,
        )
        criteria = "$METRIC > $threshold, trait overlap < $OVERLAP_THRESHOLD"
        ax_count = Axis(
            fig[row, 1];
            title="Divergent nodes through time ($criteria)",
            xlabel="node age (Myr)",
            ylabel="cumulative nodes",
            xreversed=true,
            yscale=log10,
            yticks=([1, 3, 10, 30, 100, 300], ["1", "3", "10", "30", "100", "300"]),
        )
        divergence_through_time!(ax_count, classes)
        ax_prop = Axis(
            fig[row, 2];
            title="Proportion of each class through time",
            xlabel="node age (Myr)",
            ylabel="cumulative proportion of the class",
            xreversed=true,
        )
        divergence_through_time!(ax_prop, classes; proportion=true)
        Legend(fig[row, 3], ax_prop; framevisible=false)
    end
    linkxaxes!(contents(fig[:, 1:2])...)
    fig
end
divergence_time
# save("figures/Divergent nodes through time.png", divergence_time)
