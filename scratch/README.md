# Scratch from the border-lines session (Nov 2026)

Copied from the session scratchpad. The drivers expected a persistent Julia server
(`server.jl`, run through `run.sh`) holding the workshop data and the cached results.
They are a record, not runnable as they stand. Absolute paths point at the old scratchpad.

- `sosign_defs.jl`, `sos1*.jl`, `sos2.jl`, `sos3.jl`: lines at the consensus-SOS sign change,
  merged with an |SOS| side cost (the 29 Nov digression).
- `sheet1.jl` -> `figs/cluster_sheet_1..7.png`: each cluster's SOS with its strict and
  one-member lines.
- `figs/seasia_borneo.png`: four-panel Borneo figure, a candidate for the supplementary material.
- `env/`: the Julia environment the server ran in. Its `[sources]` block (Nodiv and NodivMakie
  from local dev checkouts) is removed and `Manifest.toml` is not committed, because both held
  absolute dev paths. To rebuild it, `Pkg.develop(path=...)` the local Nodiv (branch
  `sos-consensus`) and NodivMakie checkouts into this environment.
- `shp/`: a small environment with Shapefile only.
- `coast50.csv`: Natural Earth 1:50m coastline points; `mm1_results.jld2`: the joint
  one-member lines from `mm1.jl`.
