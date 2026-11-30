# The trait rows (from `addtraits!`) of the species in `asm` that descend from `node`
function _clade_traits(asm, tree, node)
    species = Set(nodespecies(tree, node))
    return filter(r -> r.name in species, traits(asm))
end

"""
    genera(asm, tree, node)

The sorted genera of the species in `asm` that descend from `node` in `tree`. The genus is
the first part of the species name, e.g. "Accipiter" of "Accipiter_badius".
"""
function genera(asm, tree, node)
    species = _clade_traits(asm, tree, node).name
    return sort!(unique(String.(first.(split.(species, "_")))))
end

"""
    families(asm, tree, node)

The sorted families (the AVONET `Family1` trait) of the species in `asm` that descend from
`node` in `tree`.
"""
function families(asm, tree, node)
    return sort!(unique(String.(_clade_traits(asm, tree, node).Family1)))
end

"""
    orders(asm, tree, node)

The sorted orders (the AVONET `Order1` trait) of the species in `asm` that descend from
`node` in `tree`.
"""
function orders(asm, tree, node)
    return sort!(unique(String.(_clade_traits(asm, tree, node).Order1)))
end

# `taxa` as lines of `perline`, cut to the first `n`
function _taxa_list(taxa, n; perline=4)
    shown = first(taxa, n)
    lines = [
        join(shown[i:min(i + perline - 1, end)], ", ") for i in 1:perline:length(shown)
    ]
    length(taxa) > n && push!(lines, "… and $(length(taxa) - n) more")
    return join(lines, "\n")
end

"""
    taxa_text(asm, tree, node; norders=4, nfamilies=8, ngenera=6)

The taxa of the species in `asm` below `node`, for a hover label: the order (or the
orders, if there are several, the first `norders`), then the first `nfamilies` families if there are several,
else the family and its first `ngenera` genera.
"""
function taxa_text(asm, tree, node; norders=4, nfamilies=8, ngenera=6)
    fams = families(asm, tree, node)
    isempty(fams) && return ""
    ords = orders(asm, tree, node)
    head = if length(ords) > 1
        "$(length(ords)) orders:\n" * _taxa_list(ords, norders; perline=3)
    else
        only(ords)
    end
    length(fams) > 1 &&
        return head * "\n$(length(fams)) families:\n" * _taxa_list(fams, nfamilies)
    return head * "\n" * only(fams) * "\n" * _taxa_list(genera(asm, tree, node), ngenera)
end

"""
    split_taxa_text(asm, tree, node; colors=clade_colors(:RdYlBu), kwargs...)

The taxa below `node` for a hover label, as rich text: [`taxa_text`](@ref) of each of its
two child clades, the first child's in `colors[1]` and the second's in `colors[2]`. The
default colours are the explorers' clade colours (blue for the first child, red for the
second), as on the tree's branches and in the SOS maps. A node with fewer than two children
gets its own `taxa_text`. `kwargs` go to `taxa_text`.
"""
function split_taxa_text(asm, tree, node; colors=clade_colors(:RdYlBu), kwargs...)
    children = getnodename.(Ref(tree), getchildren(tree, node))
    length(children) < 2 && return rich(taxa_text(asm, tree, node; kwargs...))
    # the first two children, as `focus_colors` colours the tree
    parts = Any[]
    for (child, color) in zip(children[1:2], colors)
        text = taxa_text(asm, tree, child; kwargs...)
        isempty(text) && continue
        isempty(parts) || push!(parts, "\n")
        push!(parts, rich(text; color))
    end
    return rich(parts...)
end

"""
    taxa_hover!(explorer, asm, tree; colors=clade_colors(:RdYlBu))

Add [`split_taxa_text`](@ref) to the hover labels of the tree of `explorer` (from
`node_explorer` or `explorer_tree!`), and of its ordination if it has one: the taxa of the
two child clades in `colors`. Returns `explorer`.
"""
function taxa_hover!(explorer, asm, tree; colors=clade_colors(:RdYlBu))
    base = explorer.treeplot.hoverlabel[]
    cache = Dict{String,Any}()
    function label(n)
        return get!(cache, n) do
            return rich(string(base(n)), "\n", split_taxa_text(asm, tree, n; colors))
        end
    end
    explorer.treeplot.hoverlabel = label
    if hasproperty(explorer, :ordination) && explorer.ordination !== nothing
        explorer.ordination.hoverlabel = label
    end
    return explorer
end

"""
    cluster_nodecolors(clusters; unclustered=:gray70)

A Dict of node name => the colour of its cluster in `clusters` (from Nodiv's
`sos_clusters`), in the colours of `sos_cluster_heatmap` and `cluster_tree`, for the
`nodecolor` of an `ordinationplot`. The nodes in no cluster of more than one node get
`unclustered`.
"""
function cluster_nodecolors(clusters; unclustered=:gray70)
    colors = cluster_colors(length(clusters.labels))
    return Dict(
        n => haskey(clusters.labels, c) ? colors[clusters.labels[c]] : to_color(unclustered)
        for (n, c) in clusters.groups
    )
end

"""
    color_by_clusters!(explorer, clusters; unclustered=:gray70)

Colour the points of the ordination of `explorer` (from `node_explorer`) by their cluster
in `clusters`, as [`cluster_nodecolors`](@ref). Returns `explorer`.
"""
function color_by_clusters!(explorer, clusters; unclustered=:gray70)
    explorer.ordination === nothing && return explorer
    explorer.ordination.nodecolor = cluster_nodecolors(clusters; unclustered)
    return explorer
end

"""
    taxa_image_hover!(explorer, asm)

Add the family and order under the species name in the hover labels of the species images
of `explorer` (from `node_explorer` or `explorer_tree!`): those around the tree, and those
in the corner of the child-clade maps. Returns `explorer`.

NodivMakie has no option for the image labels, so this re-attaches its internal
`_image_hover!` with the new text (a replacement label must be of the same type as the old
one).
"""
function taxa_image_hover!(explorer, asm)
    t = traits(asm)
    taxon = Dict(zip(t.name, zip(t.Family1, t.Order1)))
    function relabel(text)
        lines = split(text, "\n")
        sp = replace(first(lines), " " => "_")
        haskey(taxon, sp) || return text
        fam, ord = taxon[sp]
        return join([first(lines); "$fam, $ord"; lines[2:end]], "\n")
    end
    if explorer.images !== nothing
        scene = explorer.images.axis.scene
        for p in explorer.images.plots
            p isa Image || continue
            NodivMakie._image_hover!(p, scene, relabel(p.inspector_label[](p, 1, nothing)))
        end
    end
    hasproperty(explorer, :panel) || return explorer
    # the child-clade images change with the node shown
    for ax in explorer.panel.axes[3:4]
        ax === nothing && continue
        for p in ax.scene.plots
            p isa Image || continue
            old = p.inspector_label[]
            text = lift(_ -> relabel(old(p, 1, nothing)), explorer.panel.node)
            NodivMakie._image_hover!(p, ax.scene, text)
        end
    end
    return explorer
end

"""
    cluster_depths(cons, tree)

One row per cluster of `cons` (an `SOSConsensus`): its label, its number of nodes, and the
mean, median, minimum and maximum of their age and depth in `tree`. Age is the time
before present of the node, in the units of the branch lengths (the tree is ultrametric);
depth is the number of nodes between the node and the root (the root has depth 0).
"""
function cluster_depths(cons, tree)
    height = maximum(getheight(tree, leaf) for leaf in getleaves(tree))
    rows = map(eachindex(cons.labels)) do k
        nodes = cons.members[k]
        age = [height - getheight(tree, n) for n in nodes]
        depth = [length(getancestors(tree, n)) for n in nodes]
        return (;
            cluster=cons.labels[k],
            nodes=length(nodes),
            age_mean=mean(age),
            age_median=median(age),
            age_min=minimum(age),
            age_max=maximum(age),
            depth_mean=mean(depth),
            depth_median=median(depth),
            depth_min=minimum(depth),
            depth_max=maximum(depth),
        )
    end
    return DataFrame(rows)
end

const DEPTH_TABLE_NOTE = (
    "Only clusters with at least two nodes are shown. Clusters are numbered in tree " *
    "order, by their most basal node. <i>n</i>, number of divergent nodes in the " *
    "cluster; node age, time before present of the split; depth, number of nodes " *
    "between the node and the root (root = 0)."
)

_fmt1(x) = string(round(x; digits=1))
function _depth_cells(r)
    return (
        string(r.cluster),
        string(r.nodes),
        _fmt1(r.age_mean),
        _fmt1(r.age_median),
        _fmt1(r.age_min) * "–" * _fmt1(r.age_max),
        _fmt1(r.depth_mean),
        _fmt1(r.depth_median),
        string(r.depth_min) * "–" * string(r.depth_max),
    )
end

"""
    depth_table_latex(df, caption; label, note=DEPTH_TABLE_NOTE)

A journal-style LaTeX table (needs the booktabs package) of `df` from `cluster_depths`:
the caption above, spanning headers over the age and depth columns, the note below.
"""
function depth_table_latex(df, caption; label, note=DEPTH_TABLE_NOTE)
    tex(s) = replace(s, "<i>n</i>" => "\$n\$", ">" => "\$>\$", "–" => "--")
    lines = [
        "\\begin{table}[ht]",
        "\\centering",
        "\\caption{$(tex(caption))}",
        "\\label{$label}",
        "\\begin{tabular}{@{}lr@{\\hspace{1.5em}}rrc@{\\hspace{1.5em}}rrc@{}}",
        "\\toprule",
        " & & \\multicolumn{3}{c}{Node age (Myr)} & \\multicolumn{3}{c}{Depth (nodes from root)} \\\\",
        "\\cmidrule(lr){3-5} \\cmidrule(l){6-8}",
        "Cluster & \$n\$ & Mean & Median & Range & Mean & Median & Range \\\\",
        "\\midrule",
    ]
    append!(lines, [tex(join(_depth_cells(r), " & ")) * " \\\\" for r in eachrow(df)])
    append!(
        lines,
        [
            "\\bottomrule",
            "\\end{tabular}",
            "",
            "\\vspace{2pt}\\parbox{\\linewidth}{\\footnotesize \\textit{Note}: $(tex(note))}",
            "\\end{table}",
        ],
    )
    return join(lines, "\n") * "\n"
end

const _DEPTH_TABLE_CSS = """
@page { size: A4; margin: 22mm 20mm; }
body { font-family: "Times New Roman", Times, serif; font-size: 10pt; color: #000; }
.tab { break-inside: avoid; break-after: page; }
.caption { margin: 0 0 4pt 0; line-height: 1.3; }
table { border-collapse: collapse; width: 100%; font-variant-numeric: tabular-nums; }
th, td { padding: 1.6pt 6pt; text-align: right; white-space: nowrap; font-weight: normal; }
th.l, td.l { text-align: left; }
th.c, td.c { text-align: center; }
thead tr.top th { border-top: 1.2pt solid #000; padding-top: 4pt; }
thead tr.top th.grp { border-bottom: 0.5pt solid #000; text-align: center; }
thead tr.sub th { border-bottom: 0.7pt solid #000; padding-bottom: 3pt; }
tbody tr:first-child td { padding-top: 3pt; }
tbody tr:last-child td { border-bottom: 1.2pt solid #000; padding-bottom: 4pt; }
.note { margin-top: 4pt; font-size: 9pt; line-height: 1.3; }
"""

"""
    depth_tables_html(tables; note=DEPTH_TABLE_NOTE)

The same tables as `depth_table_latex` as one HTML page, one table per printed page;
`tables` is a list of `(name, caption, df)`. Print it to PDF from a browser.
"""
function depth_tables_html(tables; note=DEPTH_TABLE_NOTE)
    esc(s) = replace(s, ">" => "&gt;")
    io = IOBuffer()
    print(io, "<!doctype html><html><head><meta charset='utf-8'><style>")
    print(io, _DEPTH_TABLE_CSS, "</style></head><body>\n")
    for (name, caption, df) in tables
        print(io, "<div class='tab'><p class='caption'><b>$name.</b> $(esc(caption))</p>")
        print(
            io,
            "<table><thead><tr class='top'><th class='l' rowspan='2'>Cluster</th>",
            "<th rowspan='2'><i>n</i></th><th></th>",
            "<th class='grp' colspan='3'>Node age (Myr)</th><th></th>",
            "<th class='grp' colspan='3'>Depth (nodes from root)</th></tr>",
            "<tr class='sub'><th></th><th>Mean</th><th>Median</th><th class='c'>Range</th>",
            "<th></th><th>Mean</th><th>Median</th><th class='c'>Range</th></tr></thead><tbody>\n",
        )
        for r in eachrow(df)
            c = _depth_cells(r)
            print(
                io,
                "<tr><td class='l'>$(c[1])</td><td>$(c[2])</td><td></td>",
                "<td>$(c[3])</td><td>$(c[4])</td><td class='c'>$(c[5])</td><td></td>",
                "<td>$(c[6])</td><td>$(c[7])</td><td class='c'>$(c[8])</td></tr>\n",
            )
        end
        print(io, "</tbody></table><p class='note'><i>Note</i>: $note</p></div>\n")
    end
    print(io, "</body></html>\n")
    return String(take!(io))
end
