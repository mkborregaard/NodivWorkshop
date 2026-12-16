function npieces(sv)
    seen = falses(length(sv)); n = 0
    for s in (1, -1), i in findall(==(s), sv)
        seen[i] && continue
        stack = [i]; seen[i] = true; sz = 0
        while !isempty(stack)
            c = pop!(stack); sz += 1
            for j in nbrs[c]; (!seen[j] && sv[j] == s) && (seen[j] = true; push!(stack, j)); end
        end
        sz >= 10 && (n += 1)
    end
    n
end
closed(L) = sum(ls -> count(l -> length(l) > 3 && norm(l[1] - l[end]) < 1e-3, ls), L)
for (nm, sps_, L) in (("strict", sps, R.L), ("one member", spm, LM))
    pc = [npieces(view(s.cons.split, :, s.k)) for s in sps_]
    @printf("%s: side pieces (>= 10 cells) per split, median %d (max %d); closed loops among the merged lines: %d\n", nm, median(pc), maximum(pc), closed(L))
end
