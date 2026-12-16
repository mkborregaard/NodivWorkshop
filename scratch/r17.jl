c17m1 = cons_mm(1.7, 1)
println("rms > 1.7: ", length(divergent_nodes(res_g; by=:rms, threshold=1.7)), " divergent nodes, ", length(c17m1.labels), " clusters of 2 or more (rms > 1.5: ",
    length(divergent_nodes(res_g; by=:rms, threshold=1.5)), " nodes, ", length(M1.cons2.labels), " clusters; rms > 2: ", length(divergent_nodes(res_g; by=:rms, threshold=2)), " nodes, ", length(M1.cons1.labels), ")")
RUN["m1_p50_r17"] = run_joint(M1.cons1, c17m1, "1.7", 50, "onemember_p50_rms17",
    "One member enough, side pieces of at least 50 cells, finer level at rms > 1.7: consensus border lines (sea gaps up to 3000 km, merged within 2 band half-widths)")
