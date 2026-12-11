println(isdefined(Main, :tree), " ", names(traits(birds_g))[1:min(end, 30)])
# coastline, projected
using DelimitedFiles
cst = readdlm(joinpath(SCR, "coast50.csv"), ',')
COAST = Vector{Point2f}[]
let cur = Point2f[], id = cst[1, 1]
    for r in eachrow(cst)
        if r[1] != id
            push!(COAST, cur); cur = Point2f[]; id = r[1]
        end
        push!(cur, Point2f(P.a + P.b * r[2], P.c + P.d * sind(r[3])))
    end
    push!(COAST, cur)
end
println(length(COAST), " coast rings")
# Borneo: per-split (unmerged, no cap) line length inside the box
bx = (108.5, 119.5, -4.5, 7.5)
inbox(q) = X(bx[1]) < q[1] < X(bx[2]) && Y(bx[3]) < q[2] < Y(bx[4])
function boxlen(ls)
    (ls === nothing || isempty(ls)) && return 0.0
    s = 0.0
    for l in ls, i in 2:length(l)
        inbox(l[i]) && inbox(l[i-1]) && (s += norm(l[i] - l[i-1]))
    end
    s
end
for (nm, cons, B) in (("2", regions_g.cons1, MW[Inf].b2), ("1.5", regions_g.cons2, MW[Inf].b15))
    for k in eachindex(B)
        L = boxlen(B[k]); L > 300 && println("$nm·$k: $(round(Int, L)) km in the Borneo box; members ", cons.members[k])
    end
end
