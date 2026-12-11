using Shapefile: Shapefile
include(joinpath(WT, "border_lines.jl")); include(joinpath(WT, "joint_borders.jl"))
@time LP = land_polygons("/Users/cvg147/Documents/github/NodivWorkshop/data/naturalearth/ne_50m_land.shp", birds_g)
println(length(LP), " polygons, ", sum(p -> length(p.interiors), LP), " holes")
CP = LP; fig = mk("Coastline from land_polygons (with holes)")
save(joinpath(SCR, "figs", "landpoly_check.png"), fig)
