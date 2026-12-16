# Regionalisation from SOS consensus splits: status and next steps

*Status as of 2026-12-03. This file is where a new working session picks up the regionalisation work. The method itself is documented in `sos_pattern_grouping_design.md` (sections "Consensus splits per cluster" and "Regionalisation from the consensus splits"); this file records where the work stands, what was decided, and what comes next.*

## Where the code is (2026-12-11)

The regionalisation work is kept apart from `script.jl`, as it may become a paper of its own. It still builds on `script.jl`, which saves what the work needs to `data/script_results.jld2`. Each script loads the results of the one before it:

| Step | Script | Helpers | Saves |
|---|---|---|---|
| SOS clusters | `script.jl` (its last block) | `functions.jl` | `data/script_results.jld2` |
| Consensus splits and gridded regions | `consensus_regions.jl` | `consensus_regions_functions.jl` | `data/consensus_regions.jld2` |
| Border lines | `consensus_borders.jl` | `consensus_borders_functions.jl`, `consensus_borders_joint.jl` | `data/consensus_borders.jld2` |

`traitsscript.jl` likewise saves its overlaps and divergence classes to `data/traitsscript_results.jld2`. Both `consensus_*` scripts need `sos_consensus` from the unreleased `sos-consensus` branch of Nodiv.

## Where to resume

**The next step is to offer the user a sensitivity check of the gridded regions** (see "Next step" below), before anything else. Do not start it without the user's go-ahead.

**Do not use the Holt et al. regions** in any way (training, tuning or validation). The border-lines session records this as the user's rule. An earlier status offered a comparison with Holt et al. 2013 as an option here; that conflicts with the rule, so it is withdrawn unless the user says otherwise.

The user has not decided which is the main output: the **gridded regions** (this branch) or the **consensus border lines** (branch `sos-border-lines-maxwater`). Both start from the same consensus splits.

## State of the code

| Repository | Branch | State |
|---|---|---|
| Nodiv | `sos-consensus` (a4b7c06) | `sos_consensus` / `SOSConsensus`, tested; pushed to GitHub, **not released** (no version bump, no tag: the user said not yet) |
| NodivWorkshop | `sos-consensus-regions` | 0d70655 regionalisation (`regions.jl`, script section), bc79b3f mean consensus SOS sheets and cluster depth tables, 2fb72eb PNG illustrations, plus this file. Pushed to GitHub |
| NodivWorkshop | `sos-border-lines` → `sos-border-lines-maxwater` | Border-line alternative, in its own worktree (`NodivWorkshop-border-lines`), with an untracked `scratch/` of prototypes and figures whose `CLAUDE.md` is that work's status. Pushed to GitHub. Branched from 0d70655 |
| NodivWorkshop | `main` | Pushed, pins the released Nodiv 0.4.0 and NodivMakie v0.5.0 |
| NodivMakie | `main` | Clean, released v0.5.0 |

**Running it.** The workshop pins Nodiv 0.4.0, which has no `sos_consensus`, so the regionalisation only runs against a Nodiv with the `sos-consensus` commit on top of 0.4.0 (the branch was cut from 0.3.0 and must be rebased first: the cache, `data/node_analysis_nodiv0.4.jld2`, holds Nodiv 0.4 `NodeMetrics`). Do it in a throwaway environment outside the repo (the workshop commits released versions only, never dev paths): a temporary project with the workshop's dependencies plus CSV, Clustering and Colors, and `[sources]` entries pointing Nodiv (and, if needed, NodivMakie) at the local checkouts. Then run `consensus_regions.jl` in it, after the last block of `script.jl` has written `data/script_results.jld2`; both work from the cached `data/node_analysis_nodiv0.4.jld2` (`res_e`, `res_g`). **Never re-run `node_metrics`** (the expensive step); nothing here invalidates the cache. To make the branch runnable from committed state, Nodiv needs a release with `sos_consensus` (0.4.1) — the user's call.

**Outputs** go to `figures/` (gitignored, on Google Drive): `Geo SOS regions.png`, `Env SOS regions.png`, `Env SOS consensus splits on the map.png`, the consensus split sheets, `Geo SOS consensus mean rms 1.5.png`, `Env SOS consensus mean rms 2.png`, `Cluster depth tables.pdf/.tex/.html` and the two `Cluster depths … .csv`.

## Decisions the user has made

- Consensus by the **mean SOS** of the oriented members; a third **unresolved** class; both spaces; **multi-node clusters only**.
- Geography uses the **strict** thresholds (minsos 1, minagreement 0.75); the lenient defaults fragment the subregions (63 instead of 19).
- Climate space needs a tolerance; **6/3** reads cleanest, 4/2 is shown alongside.
- Transitions (hatching) only between **neighbouring** regions; undecided cells are one light grey.
- Mean consensus sheets: one colour scale per space, clipped at the 98% quantile of |mean|; cells covered by fewer than `minmembers` nodes are grey (one node's SOS is not a consensus).
- Tables in classic paper layout (three rules, no verticals); there is no LaTeX on the machine, so the PDF is printed from HTML with headless Chrome and the `.tex` is kept for manuscripts.
- **Deferred:** closing the Palearctic latitudinal belts ("leave them"); choosing the border-line method ("will take some more thinking"); the Nodiv release.
- Unconfirmed: that the tree's branch lengths are in Myr (the depth tables assume so; tree height 116.88).

## Results so far (geography, strict)

8 regions, 19 subregions; 79% of cells clearly placed, 6% transition, 16% undecided. Details are in the design doc. In short: Nearctic, Neotropics, southern South America, Palearctic, Afrotropics, Indo-Malaya, New Guinea/Wallacea, Australia; transitions in Mexico, Beringia, Cerrado/Atlantic Forest, southern China and northern Australia; undecided mainly Sahara–Arabia, the high Arctic and oceanic islands; disjunct parts Madagascar → Indo-Malaya, Sulawesi/Philippines → Australia, Texas/NE Mexico → Neotropics. Climate: 6 regions at 6/3 (91% clear), 10 at 4/2 (81%).

## Open gaps

1. **Robustness (sensitivity check)** — not done. All settings are choices, not estimates.
2. **External validation** — none; the Holt et al. regions are ruled out (see above), so any other comparison is for the user to decide.
3. **Attribution** — no table or map yet of which clusters (clades) draw each border, though the split signatures hold it.
4. **Palearctic belts** — deferred by the user.
5. **Reproducibility** — needs a Nodiv release with `sos_consensus` (0.4.1).

## Next step: the sensitivity check (proposal, to be agreed with the user)

Vary one setting at a time around the baseline, and record for each run the number of regions and subregions, the shares of clear / transition / undecided cells, and the agreement of the region partition with the baseline on the cells clearly placed in both (adjusted Rand index, or variation of information; region labels differ between runs, so compare partitions, not labels). A per-cell stability map (the share of runs in which a cell stays in the region that matches its baseline region) shows where the borders are firm.

| Setting | Baseline | Suggested range |
|---|---|---|
| `REGION_RADIUS` | 5 | 3, 4, 6, 8 |
| `REGION_MINPIECE` | 10 | 5, 20 |
| `minsize1` / `minsize2` | 50 / 30 | halved, doubled |
| strict `minsos` | 1.0 | 0.5, 1.5 |
| strict `minagreement` | 0.75 | 0.6, 0.9 |
| `SIMCUT` (changes the clusters) | 0.6 | 0.5, 0.7 |
| rms thresholds (regions / subregions) | 2 / 1.5 | 2.5 / 1.5, 2 / 1.25 |
| climate tolerances | 6/3, 4/2 | 5/2, 7/3 |

All runs work from the cached `res_e` / `res_g`; none needs `node_metrics`. The `SIMCUT` and threshold runs recompute only the cheap clustering and consensus.
