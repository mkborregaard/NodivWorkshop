# Border lines for the SOS consensus splits: status (as of 3 Dec 2026)

This is the hand-over for the work on drawing border lines between the sides of each SOS
consensus cluster's split, overlaid on a world map. Read it before carrying on. The folder
is the old session scratchpad, copied here. Since 4 Dec 2026 it is committed on
`sos-border-lines-maxwater` (code, notes, `env/` and a few figures; see `README.md` for what
the files are). The short status is `docs/border_lines_status.md`.

## Standing constraints
- **Don't edit Nodiv** or switch its branch. All code goes in the workshop (not Nodiv, not
  NodivMakie).
- **Never run `node_metrics` / `node_analysis`.** Work from the cached `res_g` in
  `data/node_analysis.jld2`.
- **Never run `script.jl` in this worktree.** `data/` is a git-ignored symlink this worktree
  lacks, so the script would start the expensive recompute. Load data from the main checkout
  (`/Users/cvg147/Documents/github/NodivWorkshop/data`) by absolute path. Don't copy or
  commit data. The one exception is the Natural Earth land file, now in
  `data/naturalearth/` (user's choice).
- **The Holt et al. regions are not used** in any way (training, tuning or validation).
- Style: lowercase_underscore names, BlueStyle, JuliaFormatter 2.14 on new code only.
- Commit only when the user asks. **Push only when the user OKs that push** (ask each
  time). The workshop commits released package versions only: no absolute `~/.julia/dev`
  paths in any committed `Project.toml` / `Manifest.toml` (so `env/Manifest.toml` stays
  untracked).
- The user often works over Remote Control: send figures as files and keep messages plain.

## Paper aim
Regionalisations are an artefact of co-occurring phylogenetic splits. Each cluster's split
gives a line, coloured by cluster, and merging the lines removes placement noise. **What
matters most is that the on-land lines are placed exactly.** Ocean lines can sit anywhere at
sea (the organisms are terrestrial), except around islands. Ocean stretches may be dropped
from the figure with a note, or handled in a second pass.

## Branches (worktree `NodivWorkshop-border-lines`; pushed to GitHub on 3 Dec 2026 at the user's request)
- `sos-border-lines`
  - `6edbcac`: joint lines.
  - `ca975e0`: the `merge` option, a merge distance set from each split's band half-width.
- `sos-border-lines-maxwater` (checked out; branched from `ca975e0`)
  - `ed14d5a`: `maxwater` (km of sea crossed) plus a table in the design doc.
  - `ced13d7`: `joint_border_map` options `levels` / `level_labels` / `level_widths` / `coast`.
  - `25f58d2`: `border_uncertain` (dotted stretches); `colors`, `strength`, `uncertain` and
    `labels` options.
  - `0b6b7bf`: land drawn from the Natural Earth 1:50m coastlines (Shapefile is a workshop
    dependency, user OK'd); labels at line ends.
- `script.jl` on that branch still uses the strict consensus, no sea cap, and fixed-km
  merging of 250 km on land / 2000 km at sea.

## Method as built (`border_lines.jl`, `joint_borders.jl`)
- **Sides:** split A / B from `sos_consensus`. The field is F = blur(d_A − d_B). The line
  is its zero contour, drawn only where the coverage, betweenness, `maxland` and `maxwater`
  rules hold.
- **Joint merge:** minimise the side costs |F|·area·w plus λ × the union length of the
  drawn borders. Solved by block coordinate descent with Dinic min-cut, with a pull schedule
  (0.8, 0.6, 0.4, 0.2).
- **Merge scaling:** either fixed km (`merge_land` / `merge_water`), or band half-width
  (`merge`): w = 1/h², with h = blur((d_A + d_B)/2).
- **Each cluster counts once:** weighting by number of members (`members=true`) made no
  difference.

## Findings so far
- **Sea cap.** `maxwater` 3000 km keeps the Indo-Pacific and Arabian Sea lines and drops
  the Pacific and South Atlantic ones. 2000 km also loses the Arabian Sea and the
  equatorial Atlantic.
- **Lines across unresolved land.** Borneo is crossed by 1.5·11 merged with 1.5·13. The
  splits leave Sundaland unresolved, so midlines run across land. These stretches total
  12.7k km, 7.4% of land line length (also the Philippines, Greenland, Arabia, Cuba,
  Kyushu). Dotting them misses mid-Borneo, because coastal and island cells fill the
  straits.
- **Ethiopia loop (1.5·34).** Side A is the Congo forest, side B a small Ethiopian–Kenyan
  highland patch. The loop is a half-width merging artefact.
- **Patterns lost to unresolved cells.** Lines only mark where A meets B. In the strict
  consensus a median 52% of strong cells are unresolved, mostly because only one member
  has an SOS there; 31 of 49 clusters have less than half their |SOS| resolved. So the
  Congo basin and the Hengduan Mountains got no outline.
- **One member enough** (`minmembers=1`):
  - The resolved share rises from 24% to 59% (rms > 2) and from 11% to 52% (rms > 1.5).
  - Joint run with 50-cell pieces, rms 1.5: 39 splits, union 310k km, 2 loops.
  - The same at rms 1.7: 25 splits, union 233k km.
- **Per-cluster sheets** (`figs/cluster_sheet_1..7.png`): each cluster's consensus SOS, its
  strict line and its one-member line, own and merged.

## Sign-change digression (29 Nov; code `sosign_defs.jl`, `sos*.jl`; figures `figs/sosign_*`)
User's idea:
- Start each cluster's line where its smoothed consensus SOS changes sign, with no A / B /
  unresolved classes.
- Merge with a side cost of |SOS| per cell the line moves over. Sea costs nothing.

Results:
- **Merging on union length only fails.** Clusters copy each other's borders for free.
- **Fix:** every cluster also pays for its own length (100 SOS·km per km) plus 200 once for
  a shared stretch. That gives a 468k km union and 37 loops, and outlines the Congo basin,
  the Amazon and the Sahel.

The user's verdict: "looks more sensible" and "has many advantages", but:
1. Doubled and tripled outlines (Amazon, Congo).
2. Oval loops where the gradient is weak (along the southern border of Russia).
3. Many crossing lines in broad weak areas (Sahara).

These are what the resolved / unresolved design was meant to avoid. **The user is thinking
it over; no decision.**

Likely causes:
1. A zero line depends on each cluster's SOS offset, not on the edge of the strong area.
2. Where the gradient is shallow, the length cost shapes the line into geometric curves.
3. Large weak areas of one sign survive the length cost.

Possible hybrids:
- an |SOS| dead zone, cost max(0, |SOS| − s₀);
- draw only between strong sides;
- start the line midway between the strong sides, with the |SOS| cost for moving;
- scale the cost by each cluster's own SOS spread.

## Decisions made (user)
- Ocean placement doesn't matter. On-land precision is the goal.
- Two line widths (rms 1.5 vs 2) with a smaller difference between them; colour from the
  cluster (as in the NMDS plot); uncertain land stretches dotted.
- Labels go at line ends.
- Coastline mask from Natural Earth, stored in `data/`, with Shapefile as a workshop
  dependency.
- The Borneo four-panel figure (`figs/seasia_borneo.png`) goes in the supplementary
  material. It should be made reproducible in the workshop.
- For the unresolved-cells problem: try "one member enough", and fewer, larger pieces.

## Decisions outstanding (don't act without the user)
- Strict vs one member enough; rms 1.5 vs 1.7; minimum piece size.
- Sign-change lines vs A / B lines, or a hybrid (above).
- Sea cap (3000 km?). Merge scaling: fixed km vs half-width, and the land vs sea factor.
- Landmass-based dotting of uncertain stretches (asked, not answered).
- Line style; outlines of strong areas as a second line type.
- Leave-one-out uncertainty for line placement.
- What goes into `script.jl`, and the order to merge the branches.
