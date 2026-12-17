# Tests for the high-precision path of exhaustive.jl on pairs whose answer is known.
#   julia test_precision.jl
include("exhaustive.jl")

function mask_of(n, edges)
    prs = edge_pairs(n)
    m = UInt64(0)
    for e in edges
        b = findfirst(==(minmax(e...)), prs)
        m |= UInt64(1) << (b - 1)
    end
    return m, prs
end

bipartite(p, q, off) = [(off + i, off + p + j) for i in 1:p for j in 1:q]

failures = 0
check(name, ok) = (println(ok ? "pass  " : "FAIL  ", name); ok || (global failures += 1))
tiny = big(2.0)^(-(PREC - 60))  # same threshold as is_tie

# C6 and 2K3: equal pendant energies at every r, different ring energies.
c6, prs6 = mask_of(6, [(1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (6, 1)])
k3, _ = mask_of(6, [(1, 2), (2, 3), (1, 3), (4, 5), (5, 6), (4, 6)])
check("C6 vs 2K3, pendant r = 1 tied at 512 bits",
    abs(big_probe(c6, prs6, 6, 1, :pendant) - big_probe(k3, prs6, 6, 1, :pendant)) < tiny)
check("C6 vs 2K3, ring r = 10 separated",
    abs(big_probe(c6, prs6, 6, 10, :ring) - big_probe(k3, prs6, 6, 10, :ring)) > 1e-3)

# K_{3,4} + 2K_2 and K_{2,8} + K_1 on 11 vertices: tied at r = 1 only, both equal 18 + 4 sqrt(5).
g, prs11 = mask_of(11, vcat(bipartite(3, 4, 0), [(8, 9), (10, 11)]))
h, _ = mask_of(11, bipartite(2, 8, 0))
eg = big_probe(g, prs11, 11, 1, :pendant)
eh = big_probe(h, prs11, 11, 1, :pendant)
check("order-11 collision tied at r = 1", abs(eg - eh) < tiny)
check("order-11 value equals 18 + 4 sqrt(5)", abs(eg - (18 + 4 * sqrt(big(5)))) < tiny)
check("two-stage check calls the order-11 pair a tie at r = 1", is_tie(big_diff(g, h, prs11, 11, 1, :pendant)))
check("two-stage check separates it at r = 2", !is_tie(big_diff(g, h, prs11, 11, 2, :pendant)))
check("order-11 pair separated at r = 2",
    abs(big_probe(g, prs11, 11, 2, :pendant) - big_probe(h, prs11, 11, 2, :pendant)) > 1e-6)

# Float64 and BigFloat agree.
mu = eigvals(Symmetric(Float64.(adjacency!(zeros(Int, 11, 11), g, prs11))))
check("Float64 agrees with BigFloat to 1e-12", abs(pendant(mu, 1) - Float64(eg)) < 1e-12)

# The exact squared-spectrum key sees the pair C6, 2K3 as one class and the spectra as two.
cp(mask) = Tuple(charpoly!(zeros(Int, 6), adjacency!(zeros(Int, 6, 6), mask, prs6), zeros(Int, 6, 6), zeros(Int, 6, 6)))
check("C6 and 2K3 have different characteristic polynomials", cp(c6) != cp(k3))
check("C6 and 2K3 have the same squared-spectrum key", squared_key(cp(c6)) == squared_key(cp(k3)))

println(failures == 0 ? "all tests passed" : "$failures test(s) failed")
exit(failures == 0 ? 0 : 1)
