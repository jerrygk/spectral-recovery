#!/usr/bin/env julia
# Exhaustive test of the decorated-energy recovery theorem, and a search for
# one-sample collisions, over every graph on n vertices.
#
#   julia exhaustive.jl labelled 7               every labelled graph, n <= 7
#   geng -q 10 | julia exhaustive.jl geng 10     one graph per isomorphism class (nauty)
#
# How the answer is made reliable
# - Graphs are grouped by their exact integer characteristic polynomial, so two
#   graphs fall in the same class exactly when they are cospectral. Squared
#   spectra {mu^2} are grouped exactly too, through the integer polynomial whose
#   roots are the mu^2. No rounding of eigenvalues decides a class.
# - Decorated energies are first computed in Float64 from LAPACK eigenvalues.
#   Their error is far below 1e-12, so every pair whose values differ by less
#   than TOL = 1e-9 is recomputed at PREC-bit precision as tr sqrt(M), with the
#   matrix square root taken by the Denman-Beavers iteration in BigFloat.
#   A pair counts as tied only if it is still equal at that precision.
#
# Probes, for a graph with adjacency spectrum mu_1..mu_n:
#   pendant  F(r) = sum sqrt(mu^2 + 4r)        energy of G o K_r-bar
#   ring     H(r) = sum sqrt((mu-2)^2 + 4r)    energy of G o C_r, minus a term
#                                               that is the same for all graphs on n vertices
# Theorem test: pendant at r = 1..2n-1 and ring at the 2n-1 smallest r >= max(3, 2n-2).
# One-sample search: pendant probe alone at a single r in R_ONE (1..4 unless a third argument is given).

using LinearAlgebra, Printf

const TOL = 1e-9
const PREC = 512
const R_ONE = 1:(length(ARGS) >= 3 ? parse(Int, ARGS[3]) : 4)   # optional third argument: largest r

setprecision(BigFloat, PREC)

# ---------------------------------------------------------------- input

# Vertex pairs in graph6 order: (1,2), (1,3), (2,3), (1,4), ...
edge_pairs(n) = [(i, j) for j in 2:n for i in 1:j-1]

function adjacency!(A::Matrix{Int}, mask::UInt64, prs)
    fill!(A, 0)
    @inbounds for (b, (i, j)) in enumerate(prs)
        if (mask >> (b - 1)) & 1 == 1
            A[i, j] = 1
            A[j, i] = 1
        end
    end
    return A
end

# Edge bits of a graph6 line (n <= 62) as a mask in graph6 order.
function graph6_mask(line::AbstractString, n::Int, nbits::Int)
    u = codeunits(line)
    u[1] == n + 63 || error("graph6 line is not a graph on $n vertices: $line")
    mask = UInt64(0)
    b = 0
    @inbounds for c in 2:length(u)
        v = u[c] - 63
        for s in 5:-1:0
            b += 1
            b > nbits && return mask
            if (v >> s) & 1 == 1
                mask |= UInt64(1) << (b - 1)
            end
        end
    end
    return mask
end

edge_list(mask::UInt64, prs) = [p for (b, p) in enumerate(prs) if (mask >> (b - 1)) & 1 == 1]

# ---------------------------------------------------------------- exact keys

# Characteristic polynomial x^n + c[1] x^(n-1) + ... + c[n] by Faddeev-LeVerrier,
# exact in integers (every division is exact).
function charpoly!(c::Vector{Int}, A::Matrix{Int}, M::Matrix{Int}, AM::Matrix{Int})
    n = size(A, 1)
    fill!(M, 0)
    ck = 1
    @inbounds for k in 1:n
        mul!(AM, A, M)
        for i in 1:n
            AM[i, i] += ck
        end
        M, AM = AM, M
        t = 0
        for j in 1:n, i in 1:n
            t += A[i, j] * M[j, i]
        end
        q, rm = divrem(t, k)
        rm == 0 || error("Faddeev-LeVerrier division was not exact")
        ck = -q
        c[k] = ck
    end
    return c
end

# Monic polynomial whose roots are the mu^2, from p(x) p(-x) = (-1)^n prod (x^2 - mu^2).
function squared_key(c::NTuple{N,Int}) where {N}
    a = zeros(Int, N + 1)            # a[k+1] = coefficient of x^k in p
    a[N+1] = 1
    for k in 1:N
        a[N-k+1] = c[k]
    end
    P = zeros(Int, 2N + 1)           # P[m+1] = coefficient of x^m in p(x) p(-x)
    for k in 0:N, l in 0:N
        P[k+l+1] += a[k+1] * a[l+1] * (isodd(l) ? -1 : 1)
    end
    s = isodd(N) ? -1 : 1
    q = [s * P[2j+1] for j in 0:N]   # q[j+1] = coefficient of y^j, q[N+1] = 1
    q[N+1] == 1 || error("squared-spectrum polynomial is not monic")
    return ntuple(k -> q[N-k+1], N)
end

# ---------------------------------------------------------------- energies

pendant(mu, r) = sum(sqrt(m^2 + 4r) for m in mu)
ring(mu, r) = sum(sqrt((m - 2)^2 + 4r) for m in mu)

# tr sqrt(M) for a symmetric positive definite BigFloat matrix (Denman-Beavers).
function trace_sqrt(M::Matrix{BigFloat})
    n = size(M, 1)
    Y = copy(M)
    Z = Matrix{BigFloat}(I, n, n)
    target = big(2.0)^(-(precision(BigFloat) - 40)) * maximum(abs, M)
    for _ in 1:200
        Yi = inv(Y)
        Zi = inv(Z)
        Y, Z = (Y + Zi) / 2, (Z + Yi) / 2
        maximum(abs, Y * Y - M) < target && return tr(Y)
    end
    error("matrix square root did not converge")
end

function big_probe(mask::UInt64, prs, n::Int, r::Int, kind::Symbol)
    A = adjacency!(zeros(Int, n, n), mask, prs)
    B = BigFloat.(A)
    S = kind === :pendant ? B : B - 2I
    return trace_sqrt(S * S + 4r * I)
end

# |probe(a) - probe(b)| at high precision. A first pass at 128 bits settles every
# pair that differs by more than 2^-68; only the rest are recomputed at PREC bits.
function big_diff(a::UInt64, b::UInt64, prs, n::Int, r::Int, kind::Symbol)
    d = setprecision(BigFloat, 128) do
        abs(big_probe(a, prs, n, r, kind) - big_probe(b, prs, n, r, kind))
    end
    d > big(2.0)^(-68) && return d
    return abs(big_probe(a, prs, n, r, kind) - big_probe(b, prs, n, r, kind))
end

is_tie(d) = d < big(2.0)^(-(PREC - 60))

# High-precision probe values for many classes at once, spread over all threads.
function big_values(masks::Vector{UInt64}, prs, n::Int, r::Int, kind::Symbol, prec::Int)
    out = Vector{BigFloat}(undef, length(masks))
    Threads.@threads :dynamic for i in eachindex(masks)
        out[i] = setprecision(BigFloat, prec) do
            big_probe(masks[i], prs, n, r, kind)
        end
    end
    return out
end

# High-precision |probe(a) - probe(b)| for every candidate pair. Same two passes as
# big_diff, but each class is evaluated once, not once per pair, and in parallel.
function pair_diffs(pairs::Vector{Tuple{Int,Int}}, reps::Vector{UInt64}, prs, n::Int, r::Int, kind::Symbol)
    isempty(pairs) && return BigFloat[]
    function values_at(prec, sel)
        ids = unique!(sort!(vcat(first.(pairs[sel]), last.(pairs[sel]))))
        pos = Dict(id => k for (k, id) in enumerate(ids))
        v = big_values(reps[ids], prs, n, r, kind, prec)
        return [abs(v[pos[a]] - v[pos[b]]) for (a, b) in pairs[sel]]
    end
    d = values_at(128, collect(eachindex(pairs)))
    close = [k for k in eachindex(pairs) if d[k] <= big(2.0)^(-68)]
    isempty(close) || (d[close] = values_at(PREC, close))
    return d
end

# Pairs (i, j) with |v[i] - v[j]| < tol, found by sorting: any such pair lies in
# one run of consecutive gaps below tol.
function near_pairs(v::Vector{Float64}, tol::Float64)
    o = sortperm(v)
    out = Tuple{Int,Int}[]
    i = 1
    while i < length(o)
        j = i
        while j < length(o) && v[o[j+1]] - v[o[j]] < tol
            j += 1
        end
        for a in i:j-1, b in a+1:j
            v[o[b]] - v[o[a]] < tol && push!(out, minmax(o[a], o[b]))
        end
        i = j + 1
    end
    return out
end

# ---------------------------------------------------------------- main

function classify!(classes, mask::UInt64, A, M, AM, c, prs, ::Val{N}) where {N}
    adjacency!(A, mask, prs)
    charpoly!(c, A, M, AM)
    key = ntuple(k -> c[k], Val(N))
    rep, cnt = get(classes, key, (mask, 0))
    classes[key] = (rep, cnt + 1)
    return nothing
end

function run(mode::String, ::Val{N}) where {N}
    n = N
    prs = edge_pairs(n)
    nbits = length(prs)
    A = zeros(Int, n, n); M = similar(A); AM = similar(A); c = zeros(Int, n)
    classes = Dict{NTuple{N,Int},Tuple{UInt64,Int}}()   # charpoly => (representative, size)
    ngraphs = 0
    t0 = time()

    if mode == "labelled"
        n <= 7 || error("labelled mode is meant for n <= 7")
        for mask in UInt64(0):UInt64((1 << nbits) - 1)
            classify!(classes, mask, A, M, AM, c, prs, Val(N))
            ngraphs += 1
        end
    elseif mode == "geng"
        for line in eachline(stdin)
            isempty(line) && continue
            classify!(classes, graph6_mask(line, n, nbits), A, M, AM, c, prs, Val(N))
            ngraphs += 1
        end
    else
        error("mode must be labelled or geng")
    end

    keys_ = collect(keys(classes))
    K = length(keys_)
    reps = [classes[k][1] for k in keys_]
    sizes = [classes[k][2] for k in keys_]
    sq = [squared_key(k) for k in keys_]
    sqids = Dict{NTuple{N,Int},Int}()
    sqof = [get!(sqids, s, length(sqids) + 1) for s in sq]
    KS = length(sqids)

    # Float64 spectra of one representative per class.
    mu = Matrix{Float64}(undef, n, K)
    Threads.@threads :static for i in 1:K
        Ai = adjacency!(zeros(Int, n, n), reps[i], prs)
        mu[:, i] = eigvals(Symmetric(Float64.(Ai)))
    end

    @printf("n = %d, mode = %s, %.1f s to read and classify\n", n, mode, time() - t0)
    @printf("  graphs read                  %d\n", ngraphs)
    @printf("  distinct spectra             %d\n", K)
    @printf("  distinct squared spectra     %d\n", KS)
    mode == "geng" && @printf("  graphs with a cospectral mate %d\n", sum(s for s in sizes if s > 1; init = 0))
    @printf("  threads                      %d\n", Threads.nthreads())
    flush(stdout)

    # ---- theorem test
    R0 = 1:2n-1
    r1 = max(3, 2n - 2)
    R1 = r1:r1+2n-2
    L = [pendant(view(mu, :, i), r) for r in R0, i in 1:K]
    H = [ring(view(mu, :, i), r) for r in R1, i in 1:K]
    cand = near_pairs(L[1, :], TOL)
    pendant_tied = 0; both_tied = 0; bigchecks = 0; minbig = Inf; floaterr = 0.0
    for (a, b) in cand
        all(abs(L[k, a] - L[k, b]) < TOL for k in eachindex(R0)) || continue
        if sqof[a] == sqof[b]
            tied = true                # equal squared spectra: equal pendant energies exactly
        else
            bigchecks += 1
            d = maximum(big_diff(reps[a], reps[b], prs, n, r, :pendant) for r in R0)
            minbig = min(minbig, Float64(d))
            tied = is_tie(d)
        end
        tied || continue
        pendant_tied += 1
        all(abs(H[k, a] - H[k, b]) < TOL for k in eachindex(R1)) || continue
        bigchecks += 1
        d = maximum(big_diff(reps[a], reps[b], prs, n, r, :ring) for r in R1)
        minbig = min(minbig, Float64(d))
        is_tie(d) && (both_tied += 1)
    end
    # Float64 against BigFloat on a spread of classes.
    for i in round.(Int, range(1, K, length = min(K, 25)))
        for r in (first(R0), last(R0))
            floaterr = max(floaterr, abs(Float64(big_probe(reps[i], prs, n, r, :pendant)) - L[r, i]))
        end
    end
    @printf("\n  Theorem test: pendant at r = %d..%d, ring at r = %d..%d\n", first(R0), last(R0), first(R1), last(R1))
    @printf("  pairs of distinct spectra     %d\n", K * (K - 1) ÷ 2)
    @printf("  unseparated by pendant probe  %d\n", pendant_tied)
    @printf("  unseparated by both probes    %d\n", both_tied)
    @printf("  pairs recomputed at %d bits  %d%s\n", PREC, bigchecks, bigchecks > 0 ? @sprintf(" (smallest difference %.2e)", minbig) : "")
    @printf("  largest Float64 error seen    %.1e\n", floaterr)
    if K <= 3000
        mind = Inf
        for a in 1:K-1, b in a+1:K
            d = max(maximum(abs(L[k, a] - L[k, b]) for k in eachindex(R0)), maximum(abs(H[k, a] - H[k, b]) for k in eachindex(R1)))
            mind = min(mind, d)
        end
        @printf("  min separation, both probes   %.6e\n", mind)
    end
    flush(stdout)

    # ---- one-sample collisions among distinct squared spectra
    first_of = zeros(Int, KS)
    for i in 1:K
        first_of[sqof[i]] == 0 && (first_of[sqof[i]] = i)
    end
    @printf("\n  One-sample search: pendant probe at a single r in %d..%d, over %d squared spectra\n", first(R_ONE), last(R_ONE), KS)
    collfile = "collisions_n$(n).txt"
    open(collfile, "w") do io
        println(io, "# One-sample collisions among graphs on $n vertices: r, then the edge lists of two graphs")
        println(io, "# with different squared spectra whose pendant-decorated energies agree at that r (512-bit check).")
    end
    for r in R_ONE
        tr0 = time()
        v = [pendant(view(mu, :, first_of[s]), r) for s in 1:KS]
        cand = near_pairs(v, TOL)
        pairs = [(first_of[s], first_of[t]) for (s, t) in cand]
        d = pair_diffs(pairs, reps, prs, n, r, :pendant)
        tied = [k for k in eachindex(pairs) if is_tie(d[k])]
        rest = [Float64(d[k]) for k in eachindex(pairs) if !is_tie(d[k])]
        @printf("  r = %d: Float64 pairs closer than %.0e: %d, %d-bit check: %d tied%s (%.0f s)\n", r, TOL, length(cand), PREC, length(tied),
            isempty(rest) ? "" : @sprintf(", the others differ by at least %.2e", minimum(rest)), time() - tr0)
        open(collfile, "a") do io
            for k in tied
                a, b = pairs[k]
                println(io, r, "  ", edge_list(reps[a], prs), "  ", edge_list(reps[b], prs))
            end
        end
        for k in first(tied, 3)
            a, b = pairs[k]
            @printf("    collision: edges %s\n           vs edges %s\n", edge_list(reps[a], prs), edge_list(reps[b], prs))
        end
        length(tied) > 3 && @printf("    ... all %d listed in %s\n", length(tied), collfile)
        flush(stdout)
    end
    @printf("\n  total time %.1f s\n", time() - t0)
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) in (2, 3) || error("usage: julia exhaustive.jl labelled|geng N [largest r for the one-sample search]")
    run(ARGS[1], Val(parse(Int, ARGS[2])))
end
