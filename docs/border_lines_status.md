# Border lines for the SOS consensus splits: status and next steps

*Status as of 2026-12-04. A new working session picks up the border-line work here. The method is documented in `sos_pattern_grouping_design.md`, and the full hand-over, with every finding, is `scratch/CLAUDE.md`. This file records where the work stands, what was tried, what was decided and what is open.*

## Where the code is (2026-12-11)

The regionalisation work is kept apart from `script.jl`, as it may become a paper of its own. It still builds on `script.jl`, which saves what the work needs to `data/script_results.jld2`. Each script loads the results of the one before it:

| Step | Script | Helpers | Saves |
|---|---|---|---|
| SOS clusters | `script.jl` (its last block) | `functions.jl` | `data/script_results.jld2` |
| Consensus splits and gridded regions | `consensus_regions.jl` | `consensus_regions_functions.jl` | `data/consensus_regions.jld2` |
| Border lines | `consensus_borders.jl` | `consensus_borders_functions.jl`, `consensus_borders_joint.jl` | `data/consensus_borders.jld2` |

`traitsscript.jl` likewise saves its overlaps and divergence classes to `data/traitsscript_results.jld2`. Both `consensus_*` scripts need `sos_consensus` from the unreleased `sos-consensus` branch of Nodiv.

## Where to resume

**Wait for the user's decision on the line method** (A/B lines, sign-change lines or a hybrid, see below) before any new method work. On 29 Nov the user said of the sign-change lines: "I need to give this more thought". No decision has come since.

**Do not use the Holt et al. regions** in any way (training, tuning or validation).

The user has not decided which is the main output: these **border lines**, or the **gridded regions** (branch `sos-consensus-regions`, see `docs/regionalisation_status.md` there). Both start from the same consensus splits.

## Paper aim and standing rules

- **Aim.** A paper arguing that biogeographic regionalisations are an artefact of many co-occurring phylogenetic splits. Each cluster of SOS-similar nodes gives one line, coloured by its cluster, so **lines = clusters**. Many near-parallel lines are mostly placement noise, and **merging = removing that noise**: keep fewer boundaries, each with an uncertain centre. Exact placement on land matters most. Lines at sea can sit anywhere, except around islands.
- **Parameters** should be justifiable as noise or uncertainty scales, ideally estimated from the data, not tuned by eye.
- **Never** run `node_metrics`/`node_analysis` (work from the cached `res_g` in `data/node_analysis_nodiv0.4.jld2`), and never run `script.jl` in this worktree. It has no `data/` link, so the script would start the expensive recompute. Load data from the main checkout's `data/` by absolute path, and don't copy or commit data.
- Don't edit Nodiv or switch its branch. Write new code in BlueStyle and run JuliaFormatter on it only. Commit when the user asks, and push only when the user OKs that push.

## State of the code

| Repository | Branch | State |
|---|---|---|
| Nodiv | `sos-consensus` (a4b7c06) | `sos_consensus`, pushed, **not released**. The scratch drivers need it as a dev checkout |
| NodivWorkshop | `sos-border-lines` | 72dbc99 lines between the A/B sides (`border_lines.jl`), 6edbcac joint merge of all splits (`joint_borders.jl`), ca975e0 `merge` option (band half-width). Branched from 0d70655 on `sos-consensus-regions` |
| NodivWorkshop | `sos-border-lines-maxwater` | ed14d5a `maxwater` sea cap, ced13d7 / 25f58d2 / 0b6b7bf map styling (two widths, cluster colours, dotted uncertain stretches, Natural Earth land, labels at line ends), 2938fdb the `scratch/` folder, plus this file. Pushed |

`consensus_borders.jl` (formerly a section of `script.jl`) still uses the strict consensus, no sea cap, and fixed merging of 250 km on land and 2000 km at sea.

**`scratch/`** holds the Nov 2026 session drivers. They are a record and do not run as they stand. They expected a persistent Julia server that held the data and the cached results, with paths into the old scratchpad. `bor*`/`mw*` are the sea cap, `mm*`/`mp*`/`r17` the one-member runs, `eth*` the Ethiopia loop, `sheet1` the cluster sheets, and `sosign_defs.jl` + `sos*.jl` the sign-change experiment. `env/Project.toml` is the environment without its dev-path `[sources]`. Twelve figures are committed. The other 34 stay git-ignored on the user's first Mac. **No Julia server is running**: it was stopped on 3 Dec, and a new one is started when experiments resume.

## Parameters tried (A/B lines, geography)

| Setting | Values | Result |
|---|---|---|
| `maxwater` (km of sea crossed) | 2000, 3000, 4000, none | 3000 keeps the Indo-Pacific and Arabian Sea lines and drops the Pacific and South Atlantic ones. 2000 also loses the Arabian Sea and equatorial Atlantic |
| Merge, fixed km (`merge_land`/`merge_water`) | 250 / 2000 | maxwater 3000: 36 splits, union 209k km (unmerged 248k) |
| Merge, half-width (`merge`, w = 1/h²) | 2 | maxwater 3000: union 173k km, 74% of drawn length shared. Makes the Ethiopia loop (1.5·34) |
| `minmembers` (one member enough), 50-cell pieces | rms 1.5 / 1.7 | 39 splits, union 310k km, 2 loops / 25 splits, union 233k km, 3 loops. The resolved share of strong cells rises from 24% to 59% (rms > 2) |

## The sign-change experiment (29 Nov, scratch only)

The user's idea was to start each cluster's line where its smoothed consensus SOS (2 cells) changes sign, with no A/B/unresolved classes, and to merge with a side cost of |SOS| per cell the line moves over. Sea costs nothing. 43 splits, about 15–20 min per joint run.

| Length cost | Union | Closed loops |
|---|---|---|
| none (raw sign change) | – | – |
| own length only, 300 SOS·km per km | 702k km | – |
| union length only, 300 | 723k km | 300 |
| **own 100 + shared 200** | **468k km** | **37** |

- **Union-length-only merging fails.** Clusters copy each other's borders for free, which gives a tangle. A **per-cluster length cost** is needed: each cluster pays for its own line, plus a shared cost once per stretch.
- **The user's verdict** on own 100 / shared 200: "it sort of 'worked', as in these look more sensible", and "this map has many advantages the other one does not". The Congo basin, the Amazon and the Sahel get outlined, which the A/B version lost to unresolved cells. The problems:
  1. the Amazon outline is doubled and the Congo basin's tripled;
  2. oval loops where weak gradients get bent by the length cost (the long line along Russia's southern border);
  3. noise lines across broad weak areas (the crossing lines in the Sahara).

  These are what the resolved/unresolved design was meant to avoid. The user's words: "I need to give this more thought".
- **Likely causes:** a zero line follows each cluster's SOS offset, not the edge of its strong area; on shallow gradients the length cost alone sets the shape; large weak areas of one sign survive the length cost.
- **Hybrids to consider:**
  - an |SOS| dead zone in the side cost, max(0, |SOS| − s₀), a minsos-like soft threshold;
  - draw lines only between strong sides;
  - place the start line by the strong areas (midway between them, not at zero), and keep the |SOS| cost for moving it;
  - scale the cost by each cluster's own SOS spread (a per-cluster SOS scale).

Figures: `scratch/figs/sosign_raw_africa.png`, `sosign_joint300_africa.png`, `sosign_joint300_seasia.png` and `sosign_joint_own100_shared200.png`.

## Decisions made (user)

- On-land precision is the goal, and ocean placement doesn't matter.
- Two line widths (rms 1.5 vs 2) that differ less; colour by cluster as in the NMDS plot; uncertain land stretches dotted; labels at line ends.
- The land mask comes from Natural Earth 1:50m (in `data/naturalearth/`), with Shapefile as a workshop dependency.
- The Borneo four-panel figure (`scratch/figs/seasia_borneo.png`) goes in the supplement and should be made reproducible in the workshop.

## Open (don't act without the user)

1. **Line method:** A/B, sign change or a hybrid (above).
2. Strict vs one member enough; rms 1.5 vs 1.7; minimum piece size.
3. The sea cap (3000 km?); merge scaling (fixed km vs half-width) and the land vs sea factor.
4. Line style (strands per cluster vs strongest on top); outlines of strong areas as a second line type; dotting uncertain stretches by landmass.
5. Leave-one-out uncertainty for line placement.
6. The Nodiv release with `sos_consensus` (0.4.1). (The code now lives in `consensus_borders.jl` and its helpers, merged with the gridded regions on branch `sos-regionalisation`; see "Where the code is".)
