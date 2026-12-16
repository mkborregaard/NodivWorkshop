# The border lines of the SOS consensus splits: the border between the two sides of each
# geographic split as a smooth line over the map, and consensus border lines where the
# borders of all the splits are placed jointly, so that nearby lines merge. An alternative
# to classifying cells, as its companion consensus_regions.jl does. The helpers are in
# consensus_borders_functions.jl and consensus_borders_joint.jl, which use some of
# consensus_regions_functions.jl. See docs/sos_pattern_grouping_design.md and
# docs/border_lines_status.md.
#
# Run script.jl and then consensus_regions.jl first: this script takes its splits, the
# strict ones of the regionalisation, from data/consensus_regions.jld2. It saves its own
# results to data/consensus_borders.jld2 at the end.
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
using Shapefile: Shapefile
using SpatialEcology
using Statistics
# Loading a backend activates it, so make sure GLMakie is the one
GLMakie.activate!()

include("functions.jl")
include("consensus_regions_functions.jl")
include("consensus_borders_functions.jl")
include("consensus_borders_joint.jl")

set_theme!(; colormap=Reverse(:Spectral))

### ---- Load the objects, the node analysis and the results of script.jl ---- ###

# data/objects.jld2 is written by create_objects.jl, data/node_analysis_nodiv0.4.jld2
# and data/script_results.jld2 by script.jl (its last block saves the clusters)
const OBJECTFILE = "data/objects.jld2"
const CACHEFILE = "data/node_analysis_nodiv0.4.jld2"
const SCRIPTFILE = "data/script_results.jld2"
tree, birds_e, birds_g = load(OBJECTFILE, "tree", "birds_e", "birds_g")
res_e, res_g = load(CACHEFILE, "res_e", "res_g")
const REGIONSFILE = "data/consensus_regions.jld2"

# The strict consensus splits of the geographic regionalisation (consensus_regions.jl):
# regions_g.cons1 for the clusters at rms > 2, regions_g.cons2 for those at rms > 1.5
regions_g = load(REGIONSFILE, "regions_g")

### ---- Border lines between the sides of the consensus splits ---- ###
# EXPLORATORY (consensus_borders_functions.jl; needs the sos-consensus branch of Nodiv). An
# alternative to classifying cells: the border between side A and side B of each geographic
# split, as a smooth line over the map. It is the zero contour of the distance to the
# nearest A cell minus the distance to the nearest B cell, measured on the sphere, so it
# runs through the middle of a band of unresolved cells, and through the middle of the sea
# between sides on different continents (also across the date line). It is drawn only where
# it lies between the two sides (BORDER_MAXDETOUR) and does not reach across land the split
# doesn't cover (BORDER_MAXLAND km); water is crossed whatever its width. The splits are the
# strict ones of the regionalisation (consensus_regions.jl). See "Border lines between the
# sides of a split" in docs/sos_pattern_grouping_design.md.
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

# EXPLORATORY (consensus_borders_joint.jl): consensus border lines. The borders of all the
# splits of the overlay, placed jointly so that lines closer than a merge distance become
# one line: each split's border is free to move off its own midline, at a cost that grows
# with the area put on the wrong side, and a stretch shared by several splits is paid for
# once. Lines merge more readily over open water, where a sea gap says little about where a
# border lies. The width of a line is the number of splits with their border there. See
# "Consensus border lines found jointly" in docs/sos_pattern_grouping_design.md. The solve
# takes a few minutes.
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

### ---- Save the results ---- ###
const BORDERSFILE = "data/consensus_borders.jld2"
jldsave(
    BORDERSFILE;
    BORDER_SMOOTH,
    BORDER_MINPIECE,
    BORDER_MAXDETOUR,
    BORDER_MAXLAND,
    JOINT_MERGE_LAND,
    JOINT_MERGE_WATER,
    borders2_g,
    borders15_g,
    new15_g,
    joint_splits_g,
    joint_labels_g,
    joint_lines_g,
)
