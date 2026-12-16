closedn(L) = sum(ls -> ls === nothing ? 0 : count(l -> length(l) > 3 && norm(l[1] - l[end]) < 1e-3, ls), L)
function piecestats(cons, mp)
    ix_, iy_, _, _ = grid_index(coordinates(birds_g)); nx_ = maximum(ix_)
    pc = map(eachindex(cons.labels)) do k
        A, B = split_sides(view(cons.split, :, k), ix_, iy_, nx_; minpiece=mp)
        (isempty(A) || isempty(B)) ? 0 : npieces([i in Set(A) ? 1 : i in Set(B) ? -1 : 0 for i in axes(cons.split, 1)])
    end
    median(pc)
end
MPR = Dict{Int,Any}()
for mp in (10, 25, 50, 100)
    b2 = border_lines(M1.cons1, birds_g; bopts..., minpiece=mp, maxwater=3000.0)
    b15 = border_lines(M1.cons2, birds_g; bopts..., minpiece=mp, maxwater=3000.0)
    n15, _ = new_splits(b15, b2)
    MPR[mp] = (; b2, b15, n15)
    tot = sum(len, b2) + sum(len.(b15[n15]); init=0.0)
    @printf("minpiece %3d: splits %d (rms>2 %d, new rms>1.5 %d), drawn %.0f km, closed loops %d, median pieces per split (rms>1.5) %.0f\n",
        mp, count(haslines, b2) + count(n15), count(haslines, b2), count(n15), tot, closedn(b2) + closedn(b15[n15]), piecestats(M1.cons2, mp))
end
