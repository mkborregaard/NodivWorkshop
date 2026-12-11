# Design: grouping divergent nodes by SOS-pattern similarity

**Context.** Node-based analysis (Borregaard et al. 2014) applied to New World birds in two spaces — geographic (`birds_g`, `res_g`) and environmental (`birds_e`, `res_e`). Each space has its own set of strongly divergent nodes (RMS-SOS > 2): `divergent_e` (92 nodes) and `divergent_g` (38 nodes). The earlier intersection `divergent = divergent_e ∩ divergent_g` is no longer used. The goal is to **identify groups of nodes that exhibit very similar SOS patterns**, separately in each space. This document records the method decided on 2026-09-27 and the reasoning behind it, including the alternatives that were tried and rejected.

## The decision

- **Distance:** `D = √(1 − r²)` from `sos_distances` in Nodiv (unweighted, Pearson, `minoverlap = 3`). Until 2026-11-25 it was `D = 1 − |r|`; the clusters are the same with either (see "The form of the distance" below).
- **Grouping:** complete-linkage hierarchical clustering (`sos_clusters`), cut at an absolute similarity **|r| ≥ 0.6** (`SIMCUT` in `script.jl`). Every divergent node is in exactly one cluster; a cluster of one node is allowed. The cut is a choice the user owns and states in the methods. The data do not choose it.
- **Output:** the printed cluster membership, and the clusters on the phylogeny (`cluster_tree`). The dendrogram-ordered |r| heatmap (`sos_cluster_heatmap`) is optional.
- **Explorer:** the ordination panel of the node explorers (2-D classical MDS of the same `D`) stays, coloured by the clusters (`color_by_clusters!`). It is a projection for browsing, so distances in it are approximate. The clusters come from the full `D`, not from the 2-D picture.
- **Dropped:** the MDS eigenvalue plot, the thresholded similarity-graph communities (`sos_similarity_communities`), and the bootstrap-split clusters (`supported_clusters`).

What complete linkage at a cut means is easy to state: *every pair of nodes in a group has |r| ≥ 0.6.* The number of clusters then answers "how many groups of nodes share an SOS pattern at similarity ≥ 0.6". It does not answer "how many distinct patterns there are". The data do not support a method-independent answer to the latter (see below).

## Principles (unchanged)

**1. Sign of SOS is arbitrary per node, so the distance depends on |r|, not r.** Which daughter is "clade 1" is incidental to the node. A mirror-image SOS map is the *same* divergence geography with the labels swapped.

**2. Non-overlap is real difference, not missing information.** Two clades in disjoint regions are maximally different in where their over- and under-representation falls, so a disjoint pair gets distance 1. The same holds for pairs sharing fewer than `minoverlap` cells with both SOS defined.

**3. No ancestor–descendant exclusion.** SOS at a node compares that node's two daughters. A node and its parent are built from different partitions of different species sets, so there is no design-level reason for them to share a pattern. The data bear this out: nested (ancestor–descendant) pairs are 22% of the similar pairs and 22% of all pairs in the environmental space. So co-clustered nodes mostly mark shared geography, not shared ancestry. Do not exclude or down-weight nested pairs.

**4. A result of few or no groups is legitimate.** If the divergent nodes are largely idiosyncratic in SOS pattern, that is the finding, not a failure to be engineered away.

## Distance, as implemented

`sos_distances(res, nodes; minoverlap=3)` correlates two SOS maps over the cells where both are finite: where both nodes' daughter clades are present and the null model varies. Occupied cells where the null model cannot vary have no SOS and do not count. A pair sharing fewer than `minoverlap` such cells gets distance 1, and a constant map gets distance 1. The options exist but are not used: `method = :spearman`, `overlapweight = true` (`D = √(1 − (O·|r|)²)`, with `O` the Sørensen index of the occupied cells), and `method = :cosine` (below).

### The form of the distance (2026-11-25)

The 2-D MDS of the explorers spread nodes of one cluster far apart. With complete linkage at |r| ≥ 0.6 every pair in a cluster had `D ≤ 0.4`, yet in the environmental ordination 129 of the 241 within-cluster pairs were drawn farther apart than their `D`, up to 0.65. Classical MDS of a Euclidean distance can only shorten distances, so `1 − |r|` was not Euclidean: it breaks the triangle inequality (two maps can each correlate at 0.7 with a third and not at all with each other). In the environmental space the negative eigenvalues summed to 51% of the positive ones, in the geographic 48%.

`√(1 − r²)`, the sine of the angle between two maps, is a proper distance and ignores the sign like `|r|`. It orders the pairs exactly as `1 − |r|` does, so complete-linkage clusters cut at the same |r| are identical (checked: ARI 1 in both spaces). Only the ordination changes. With it, the within-cluster pairs drawn too far apart fell to 0 of 241 (environmental) and 3 of 61 (geographic), and the negative eigenvalue mass to 6% and 18%.

What remains, mostly in the geographic space, comes from each pair being correlated over a different set of cells. Geographic pairs share a median of 26% of the union of their SOS cells, and 83 of the 250 pairs with |r| ≥ 0.6 share less than a quarter.

**`method = :cosine`, an option not adopted.** Cells without an SOS count as 0 (no divergence), and the similarity is the uncentred |cos| over all cells, which in effect compares a pair over the union of its cells. Two clades that agree where they overlap, but each with much of its divergence outside the overlap, are then not similar. The distances are then exactly Euclidean. It changes the answer substantially: only 63 of the 250 geographic pairs with |r| ≥ 0.6 keep |cos| ≥ 0.6, against 765 of 1419 environmental pairs, and the clusters at 0.6 agree with the current ones at ARI 0.46 (geographic) and 0.41 (environmental). "No SOS" includes occupied cells where the null model cannot vary, which zero-filling also treats as no divergence. Adopting it changes the question from "do the two agree where both occur?" to "do they have the same pattern across both ranges?", which is a decision for the methods, not a fix.

**The spaces differ in size, and |r| is not comparable between them.** The environmental space has 489 climate bins, and the geographic space 17,542 cells. (Earlier versions of this document and of `script.jl` said "tens of PC bins"; that was wrong.)
- **Environmental:** pairs of divergent nodes share a median of 310 bins with SOS defined (5th percentile 71). Co-clustered pairs share a median of about 350. At 300 bins, r = 0.7 has a 95% CI of about 0.64–0.75, so the |r| values are not sampling noise.
- **Distributions:** environmental median |r| is 0.39 (90th percentile 0.74), with no pairs at distance 1. Geographic median |r| is 0.31 (90th percentile 0.81), and 11% of pairs are at distance 1. The environmental SOS maps share broad climate structure, so they are *not* mostly orthogonal. The expectation in earlier versions of this document, a near-uniform background with a few hot pairs, holds at best for the geographic space.

**`minoverlap`:** Nodiv suggests a floor of 5–10 cells for a geographic grid. At present no co-clustered pair in either space shares fewer than 10 cells, so 3 versus 5–10 changes nothing. It is a per-space setting to revisit if the node sets change. Range overlap does not drive the clustering either: co-clustered pairs share nearly all of the smaller node's SOS cells.

## Sensitivity to the cut

Complete linkage; total clusters = groups of two or more nodes + single nodes.

| cut |r| ≥ | environmental (92 nodes) | geographic (38 nodes) |
|---|---|---|
| 0.6 | 27 = 22 + 5 | 17 = 10 + 7 |
| 0.7 | 35 = 25 + 10 | 18 = 11 + 7 |
| 0.8 | 53 = 22 + 31 | 22 = 10 + 12 |

The geographic answer is stable across the range: about ten groups and a handful of single nodes. The environmental answer depends strongly on the cut, which fits a continuum of variants rather than discrete patterns (next section).

## Why the number of clusters is not chosen from the data

**Silhouette peak.** Partitions for k = 2..40 were scored by mean silhouette (single nodes scored 0) and by bootstrap stability (ARI of `cutree(k)` between the full data and 100 cell resamples). Average linkage beat complete linkage on both scores, in both spaces.
- **Geographic:** a clear optimum at k = 9–11 (silhouette 0.37–0.40, ARI 0.85–0.90).
- **Environmental:** weak structure at every k (silhouette 0.20–0.29; peak k = 8 with ARI 0.70). A silhouette below about 0.25 is conventionally read as no substantial structure.

The silhouette peak always returns some k ≥ 2 and penalises single nodes, so it cannot return the "largely idiosyncratic" result. That makes it relative in the same way as the per-space percentile cut on |r|, which was rejected for imposing the result. A null reference would be needed, but none of the available ones is valid:
- **Shuffling `D` among the pairs** breaks the transitivity that real maps have, and it gives *higher* null silhouettes than observed (environmental 0.29 vs 0.38, geographic 0.40 vs 0.51). It is uninformative, not evidence against structure.
- **Permuting the cells** doesn't work either. A joint permutation of all maps leaves `D` unchanged; independent permutations turn every map into noise with |r| ≈ 0.

**Weighted modularity (check only, not in the repo).** Complete graph with edge weight |r|, standard weighted modularity with the degree null model, and greedy agglomeration (Clauset, Newman & Moore 2004). The null is the same greedy maximisation on 50 graphs with the weights shuffled among the node pairs, which keeps the distribution of |r| but not each node's strength.
- **Environmental:** two communities (55 and 37 nodes), Q = 0.093 against a null mean of 0.040 (maximum of 50 shuffles 0.045). **This weak two-way split is the only structure in either space that beat a null.** It probably corresponds to the two broad moderate-|r| blocks visible in the environmental heatmap (not checked node by node).
- **Geographic:** three communities, Q = 0.100 against a null mean of 0.085 (maximum 0.097). No evidence of structure beyond the null.

**The methods disagree.** The modularity and silhouette-peak partitions agree poorly (ARI 0.18 environmental, 0.27 geographic). At the same k (2 environmental, 3 geographic), average linkage and modularity give an ARI of about −0.02. The number of patterns thus depends entirely on the method. An absolute, stated cut is the honest alternative.

**Complete rather than average linkage** despite average linkage's better scores: complete linkage keeps the guarantee that every pair in a group is above the cut. That guarantee is what makes an absolute cut interpretable. Complete linkage also does not chain marginal pairs into one group.

## Rejected: bootstrap splitting (`supported_clusters`)

The complete-linkage clusters were resampled over the cells, 1000 times with replacement. Any cluster that did not re-form in at least 95% of resamples was split down the dendrogram. This was dropped for two reasons.
- **It can only split, so it only raises the count.** In the environmental space at a cut of 0.7 it ended with 69 clusters: 20 groups and 49 single nodes.
- **The support is only an upper bound.** Resampling cells independently ignores the spatial (and climatic) autocorrelation of neighbouring cells.

Bootstrap support could still be reported as information about individual clusters, but it is not a rule for forming them.

## What to avoid, and why

- **UMAP / t-SNE at this n.** They are unreliable at n ≈ 100 and manufacture clusters from noise. They also build *relative* neighbourhoods, whereas the question needs an absolute notion of "similar enough".
- **Letting the 2-D MDS scatter define groups.** It is a view for browsing only.
- **Ward linkage.** It imposes spherical, Euclidean block structure.
- **A per-space percentile cut, or any rule that fixes the proportion of pairs that count as similar.** It makes the answer relative to each space and imposes the result.

## Two-space interpretation

Treat the two spaces as two questions and do not compare magnitudes between them.
- **Geographic:** do two nodes mark *the same specific break*?
- **Environmental:** do they mark *the same kind of climatic transition*, abstracted from location?

A pair similar in environmental but not geographic space marks the same climatic transition in different places, which is itself a substantive pattern.

## Follow-up

A data-chosen number of patterns would need a valid null: surrogate SOS maps that preserve their autocorrelation, as in spin or shift tests. These don't fit easily on a non-toroidal geographic grid or on the environmental bins. Block resampling of cells would likewise give more honest cluster support than independent resampling. Neither is needed for the current method.

## Consensus splits per cluster (exploratory, 2026-11-27)

*Step 1 towards a biogeographic regionalisation. Step 2 would overlay the clusters' splits so they bisect each other. Uses `sos_consensus` from the `sos-consensus` branch of Nodiv, which is not yet released. The code is in the first sections of `consensus_regions.jl`.*

The sign of a node's SOS divides the map into two areas, where one daughter clade or the other is over-represented. A cluster's consensus split divides it where the cluster's members agree. The choices: combine by the **mean SOS**, use a **third "unresolved" class**, build it for **both spaces**, and use **multi-node clusters only**.

1. **Orientation.** The sign of each member's SOS is chosen by the leading eigenvector of the members' signed `r`, computed over shared cells with the same `minoverlap` as the clustering. When every pair has `|r| ≥ s > 0.5`, the orientation is unambiguous: two maps correlating at `r ≥ s` with a third cannot correlate at `r ≤ −s` with each other. At `SIMCUT = 0.6` every cluster in both spaces oriented without conflict. 11 of 37 geographic members and 30 of 94 environmental members were flipped.
2. **Labelling.** The member first in tree order keeps its sign. Area A is where its first daughter is over-represented. Which area is "A" carries no other meaning.
3. **Consensus.** Per cell, the mean of the oriented SOS over the members with an SOS there. Members without one are left out, not counted as 0. Each member correlates with the consensus over its own cells at a median r of 0.95 (geographic) and 0.92 (environmental). The minimum is 0.85 and 0.77.
4. **Unresolved** if fewer than `minmembers = 2` members have an SOS in the cell, if fewer than half of them (`minagreement = 0.5`) have the sign of the mean, or if `|mean| < minsos` (0, off).

**What drives "unresolved".** It is almost entirely `minmembers`, not disagreement. Disagreement leaves at most 310 cells unresolved in any geographic cluster. Several geographic clusters pair a near-global node with regional ones. In cluster 1, Node 18734 covers 16,835 cells and the others 1,800 to 4,500. In cluster 9, Node 6832 covers 15,621 cells and Node 9875 covers 1,118. These are resolved only where the members overlap, as their |r| was measured only there. Outside the overlap a single node's split speaks, which is not a consensus. `minmembers = 1` would extend such splits to the whole range of the widest member. That is a choice for step 2.

## Regionalisation from the consensus splits (exploratory, 2026-11-27)

*Step 2. The consensus splits of the clusters are stacked so they bisect each other, which gives a regionalisation. The code is in `consensus_regions_functions.jl` and the section "Regionalisation from the consensus splits" of `consensus_regions.jl`. It stays in the workshop until the method settles.*

**Two levels.** Regions come from the splits of the clusters at RMS-SOS > 2. Subregions come from those at RMS-SOS > 1.5, inside each region's clearly placed cells. In the map, a region is a hue and a subregion is a lighter or darker shade of it.

**Which splits have a say.** Splits use the strict consensus thresholds: mean |SOS| ≥ 1, at least 75% of covering members agreeing, and at least 2 members. Weak or contested cells then count as "no opinion" for that split. With the lenient defaults the subregions fragment, giving 63 instead of 19.

**Method** (`classify_cells`):
1. **Candidate regions.** Codes (+1/−1/0 per split) are grouped by complete linkage, allowing at most `tol` splits on which two codes are on opposite sides; 0 never disagrees. Each group is summarised by its signature, the side most of its cells are on, per split.
2. **Scoring.** Every cell is scored against each region it contradicts on at most `tol` splits, by agreements minus disagreements with the signature:
   - one best region: the cell is clearly placed;
   - a tie between two: a transition between them;
   - otherwise: undecided.

   Groups with fewer than `minsize` clear cells are dropped, and the cells scored again.
3. **Geographic step.** Cells are scored again against only the regions with clear cells within `radius` grid steps, about 500 km; the geographic grid wraps across the date line. The comparison is otherwise purely by split pattern. Without this step, ties with far-away regions produced transitions between non-neighbours, such as India between Indo-Malaya and Australia.
4. **Specks.** Pieces of a region smaller than `minpiece` connected cells (10, or 3 climate bins) become undecided. Each connected transition zone must have a solid piece of both its regions within `radius`. Without this, a few cells that matched a distant region seeded transitions and specks of that region, as in the Sahel and Maghreb.

**Geographic result (strict, tolerance 0):** 8 regions and 19 subregions.
- **Shares of cells:** 79% clearly placed, 6% in a transition, 16% undecided.
- **Regions:** Nearctic, Neotropics (Amazonia), southern South America, Palearctic, Afrotropics, Indo-Malaya, New Guinea/Wallacea, Australia.
- **Transitions,** all between neighbours: Mexico, Beringia, the Cerrado and Atlantic Forest, southern China, northern Australia.
- **Undecided:** the Sahara–Arabia block, the high Arctic and oceanic islands. These are mostly cells that no split places, where few species live and the null model barely varies.
- **Disjunct parts of regions:** Madagascar is Indo-Malayan, Sulawesi and the Philippines are Australian, and a piece of Texas and north-eastern Mexico is Neotropical. They come from splits that pair distant areas, such as the Africa vs Asia split putting Madagascar on the Asian side.

**Climate space.** Its 22 splits are variants of two axes, cold–warm and wet–dry, so complete linkage needs a tolerance:
- **Tolerance 6/3** (regions/subregions): 6 regions; 91% of bins clear, 3% in a transition, 5% undecided.
- **Tolerance 4/2:** 10 regions; 81% / 11% / 9%.

Each geographic cell can take its climate bin's region (`climate_bins`, via `ID_env`) to show the climate regions on the map.

**Open:**
- **Palearctic bands.** The latitudinal bands of subregions in the Palearctic come from three north–south splits at RMS > 1.5 (clusters 3, 6 and 9 at that cutoff). Each has a wide unresolved belt between its sides, at different latitudes. Closing the belts, by giving each split's unresolved cells to the nearer side where both sides are in reach, would give crisp borders. That was deferred.
- **Parameters.** `radius`, `minpiece`, `minsize` and the tolerances are choices, not estimates.

## Border lines between the sides of a split (exploratory, 2026-11-28)

*An alternative to classifying cells: the border between side A and side B of each split, drawn as a smooth line over the map. The code is in `consensus_borders_functions.jl` and the section "Border lines between the sides of the consensus splits" of `consensus_borders.jl`. Geographic splits only, with the same strict consensus (`minsos = 1`, `minagreement = 0.75`, `minmembers = 2`) as the regionalisation.*

**The line.** It is the zero contour of a signed distance field: the distance to the nearest A cell minus the distance to the nearest B cell. That contour lies midway between the two sides:
- where A and B touch, it follows their boundary;
- where they are separated by unresolved cells, it runs along the middle of that band;
- where they lie on different continents, it runs through the middle of the sea between them.

Distances are great-circle distances, from each cell's longitude and latitude, so the line continues across the date line, and Beringia is one gap. The Behrmann grid stretches east–west distances by up to 2.5 times at high latitudes, so distances on it would shift the Palearctic lines. The field is evaluated on a raster at twice the grid's resolution that covers the oceans too. Before contouring:
- pieces of a side smaller than 10 connected cells are left out, so specks don't draw small loops;
- the field is smoothed (Gaussian, σ = 2 cells).

The contour is then smoothed by Chaikin corner cutting. Disjunct pieces of a side keep their own borders, so Madagascar, on the Asian side of cluster 7, gets a line through the Mozambique Channel.

**Where a line is drawn.** On the sphere the zero contour is a closed curve, so it also runs where the split has nothing to say. A point of the contour is kept only if both of these hold:
- **Between the sides:** going from the nearest A cell to the nearest B cell through the point is at most 1.15 times the shortest way (`maxdetour`), plus `smooth + 1` cells of slack for where A and B touch. This drops the tails where the contour leaves a gap, and the lines on the far side of the globe, where the two sides "meet" again the long way round.
- **Not across land the split doesn't cover:** the great circles from the point to those two cells cross at most 2000 km of land where fewer than `minmembers` members have an SOS (`maxland`). Water is free, as are unresolved cells covered by enough members. So Africa vs tropical Asia (cluster 4) gets its line through the Arabian Sea, but no line west of the Americas, which the split doesn't cover. Asia vs the Americas (cluster 32 at rms > 1.5) gets none across the Pacific, as the shortest way between them is through Beringia and uncovered Siberia and Alaska.

There is no limit on how wide a sea gap may be (`maxgap = Inf`). This was a choice, so lines run across the Pacific between Australia and South America (rms > 2 clusters 2, 3, 5 and 7) and in the southern oceans. A finite `maxgap` (km) would trim them.

**Splits without a border.** A split with fewer than 10 cells on one side after removing specks has no line: 1 of 10 at rms > 2 and 9 of 39 at rms > 1.5. These are the clusters that only one side survives the strict consensus for.

**Overlay.** All borders on one map:
- thick lines for the clusters at rms > 2;
- thin lines for those at rms > 1.5 that don't repeat one. A repeat is a split with at least 75% of its line length within 300 km of the line of one rms > 2 split (`new_splits`).

Repeats are judged on the lines, not the cells. The rms > 1.5 clusters often contain an rms > 2 cluster and resolve more of the map. They agree perfectly with it wherever both are resolved (|r| = 1 over the shared cells), yet place borders elsewhere too. Only 3 rms > 1.5 splits are dropped as repeats, all of cluster 4 (Africa vs Asia).

**Open:**
- The parameters (`smooth`, `minpiece`, `maxdetour`, `maxland`, `maxgap`) are choices, not estimates.
- The very wide sea gaps carry little information. Capping them is the obvious next choice.

## Consensus border lines found jointly (exploratory, 2026-11-28)

*The border lines above are drawn one split at a time, so where several splits put a border in the same place the overlay shows a bundle of near-parallel lines. Here the borders of all the splits in the overlay are placed together, so that lines close to each other become one line. The code is in `consensus_borders_joint.jl` and at the end of the border-lines section of `consensus_borders.jl`.*

**The energy.** Each split gives every node of the raster (twice the grid's resolution, oceans included) a side, A or B. The labels of all splits minimise:
- **Side costs.** A node on the wrong side of the split's own midline costs its area × |d_A − d_B|, the smoothed distance field of `border_lines`. Moving a stretch of border a distance x off the midline therefore costs about x² per km of border.
- **Length.** λ × the length of the union of all drawn borders. A stretch where several splits have their border is paid once. Where a split's line is not drawn (the rules of `border_lines`), its border costs its own length, with no sharing, so lines don't bend into those zones to save length.

With these costs, two parallel lines a distance δ apart merge when δ < sqrt(2λ). So λ is set from a merge distance: `JOINT_MERGE_LAND` = 250 km. Nodes in resolved cells keep their side, unless they are within 1.5 cells of the other side, and only nodes with |d_A − d_B| ≤ 1500 km may change side. With no merging the borders are exactly those of `border_lines`.

**Water.** A sea gap says little about where in it a border lies, so over open water the side costs are weighted down, by (250 / `JOINT_MERGE_WATER`)² with `JOINT_MERGE_WATER` = 2000 km. Lines up to 2000 km apart at sea can therefore merge. The weight eases from 1 on land to that value at sea over about 150 km (the land mask blurred by 1.5 cells), and islands of a few cells count as sea. Two earlier versions behaved worse:
- Charging border length more over water pushed the lines onto land and along coasts.
- A weight that stepped at the coastline made merged lines settle on the coast, where the side cost jumps (e.g. along northern Australia), and bend around small islands.

**Solving.** For one split, with all the other splits held fixed, the best labels are an exact binary min-cut, found with a Dinic max-flow. Edge weights follow Cauchy–Crofton, in true km on the equal-area grid, so a cut's cost is its length. The splits are solved in turn until no node changes side (block coordinate descent: a local optimum, not a global one). In the first four sweeps, a stretch near another split's border is already partly cheaper, with the pull falling 0.8, 0.6, 0.4, 0.2 and reaching to half the merge distance. Two lines then move towards each other step by step and meet halfway; with exact sweeps alone, one line has to jump all the way onto the other, and the merged line sits wherever the first split happened to be.

**Drawing.** Each split's line is the zero contour of its ±1 labels, blurred by 2 raster steps near land and 4 in open water, where its place is least certain. It is then trimmed by the `keep` rules of `border_lines`, bridged and smoothed as there. On the map each stretch is drawn once. Its width is the number of splits with their own line within 40 km of it (1, 2, 3, 4 or more).

**Results** for the 36 splits of the overlay (9 at rms > 2, 27 new at rms > 1.5):

| Merge distance (land / sea) | Shared with another split | Length, shared stretches counted once |
|---|---|---|
| 0 / 0 km (the lines of `border_lines`) | 30% | 452k km |
| 250 / 250 km | 54% | 371k km |
| 250 / 2000 km, eased at coasts | 67% | 323k km |

At 250 / 2000 km:
- The Atlantic is one line.
- Africa vs Asia is one line through the Indian Ocean.
- The bundle in the Pacific is down to three or four lines. They stay apart with a merge distance of 3000 or 4000 km at sea, and with a band of 4000 km at sea (`bandwater`), so neither limit keeps them apart. They straddle the island groups of the southwest Pacific; whether those islands are resolved to different sides by the splits involved has not been checked.
- Wallacea and the Philippine Sea lines are mostly shared.

**Relation to the regions.** The region edges of `classify_cells` and these lines describe the same splits but place a border differently inside a band of unresolved cells:
- A line takes the middle of its own split's band.
- In the regions, an unresolved cell never disagrees with a region, so other splits decide where in that band the edge falls. On land, the region edge lies inside the split's own band for 72% of the line length where the edge is away from the line (95% at subregion level), on average 730 km from the line.
- The regions almost never put the two sides of a split in one region (≤ 1% of line length), so the two views are consistent.

Stacking the joint labels instead of the raw +1/−1/0 splits would give regions whose borders are these lines.

**Merge distance from the band half-width (option, 2026-11-29).** Instead of hand-set merge distances, `joint_border_labels(J; merge)` weights each split's side costs by 1/h², h the half-width of that split's band at the node: (d_A + d_B) / 2, smoothed as the field and at least half a cell. Across a band of width 2h, d_A + d_B is exactly 2h. A line then moves off its midline in units of its own uncertainty, and two lines merge when they are within about `merge` half-widths of each other, on land and at sea alike, with no land/water rule. The half-widths are large: along the unmerged lines, the median is 744 km on land (10–90%: 181–1705 km) and 2885 km at sea. `members = true` also weights a split by its cluster's member count over the mean, since the consensus of n nodes places a border to about h/√n, though nested nodes are not independent.

| Half-width weights | Shared | Length, shared counted once |
|---|---|---|
| merge 1 | 78% | 286k km |
| merge 2 | 83% | 277k km |
| merge 3 | 85% | 278k km |
| merge 2, by member count | 83% | 277k km |

Lines merge much more in the Sahara–Arabia belt, the Indian Ocean and Southeast Asia, while the two main Pacific lines stay apart. The member weighting barely matters (clusters have 2–9 members, and h varies far more). Where h is very large, moving a line costs almost nothing and the cut takes the shortest way within the band, so straight lines appear (northern North America, Siberia, the Bay of Bengal, the South Atlantic). Their exact course carries no information. Not yet used in `consensus_borders.jl`.

**Capping the sea a line may cross (option `maxwater`, 2026-11-29).** For terrestrial organisms a border can lie anywhere in a sea gap, so a line through open ocean says only that the two sides differ, and most of the merging work above was spent on such lines. With `maxwater` (km), a line is drawn only where the great circles from the point to the nearest A and nearest B cell cross at most that much sea (no grid cell). Wide unresolved bands on land are unaffected, unlike with `maxgap`. Per-split lines (no merging): 563k km drawn without a cap, 325k at 4000 km, 286k at 3000 km and 240k at 2000 km.
- **All caps:** all Pacific lines and the South Atlantic go. The Mozambique Channel, Wallacea, the Tasman Sea and the Caribbean stay.
- **4000 and 3000 km:** a stretch of the equatorial Atlantic (gap about 2800 km) and the Arabian Sea stay.
- **2000 km:** both go.
- **Split set:** three rms > 1.5 splits whose only line crossed the Pacific (1.5·1, 1.5·17, 1.5·32) lose it. Two or three rms > 1.5 splits that repeated an rms > 2 line mostly at sea now count as new.

| Joint lines | Splits | Shared | Length, shared counted once |
|---|---|---|---|
| no cap, 250 / 2000 km (as committed) | 36 | 67% | 323k km |
| 4000 km, 250 / 2000 km | 35 | 49% | 221k km |
| 3000 km, unmerged | 36 | 15% | 248k km |
| 3000 km, 250 / 2000 km | 36 | 44% | 209k km |
| 3000 km, half-width merge 2 | 36 | 74% | 173k km |
| 2000 km, 250 / 2000 km | 35 | 36% | 188k km |

The shared share falls with a cap because most of the merging had happened at sea. With the cap, the half-width weights merge the land lines far more than the fixed 250 km, and most of their straight-line artefacts go with the wide sea gaps; those left are in wide land bands (Arctic North America, Siberia).

**Drawing options (2026-11-29).** `joint_border_map` can also:
- **Width by rms level** (`levels`): each stretch at the highest level among its splits, e.g. thin for rms > 1.5 and thick for rms > 2.
- **Colour by cluster** (`colors`, `strength`): a shared stretch takes the colour of its strongest split (highest level, then highest member rms), so a split that shares its whole line with a stronger one (2·6 under 2·2 on Wallace's Line) shows only in its label.
- **Labels** at an end of each split's longest line.
- **Dots** (`uncertain`, from `border_uncertain`) where the line lies on land that every split there leaves unresolved, while both sides of each are reached only across at least 100 km of sea. These are borders the splits place on large islands and peninsulas between two sides, e.g. Borneo, the Philippines, Greenland, Arabia and Cuba. The sea is measured on the 1° grid, whose coastal and small-island cells fill much of narrow straits, so in the middle of Borneo the test fails and the line is drawn solid.
- **Coastline land** (`coast`) from `land_polygons`: Natural Earth 1:50m land, v4.1.0, in `data/naturalearth/` (read with Shapefile.jl).

**Open:**
- Where two lines cross at a shallow angle they share a short stretch and part again, which leaves S-bends (e.g. off Ecuador and near Cape York).
- The merge distances, the coast easing, the band and the pull schedule are choices, not estimates.
- The solve is a local optimum and takes a few minutes.
