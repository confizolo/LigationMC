# Consistency checks of the MC code. Run from 6_LigMC:  julia --project=src test/runtests.jl
#  (1) the Binomial-by-geometric-skipping linking of the fast scanners (vis/stage1_*.jl, copied verbatim below)
#      gives the same link-count distribution as one Bernoulli trial per ring (src/Network.jl) and as Binomial(M_r, q);
#  (2) the DSMC stage-1 kinetics (src/DSMC.jl) match a deterministic integration of the same rate equations
#      (Smoluchowski equation with the cyclisation sink) for a large system.
include(joinpath(@__DIR__, "..", "src", "PolymerUtils.jl"))
include(joinpath(@__DIR__, "..", "src", "DSMC.jl"))
include(joinpath(@__DIR__, "..", "src", "Network.jl"))
using .PolymerUtils, .DSMC, .Network, Test, Random, Distributions

# the scanners' sampler: indices 1..mring linked, each independently with probability q
function skip_links(q, mring, rng)
    links = Int[]
    if q > 0
        j = 0; lq = log1p(-q)
        while true
            j += q >= 1 ? 1 : 1 + floor(Int, log(rand(rng)) / lq)
            j > mring && break
            push!(links, j)
        end
    end
    return links
end

@testset "linking: geometric skipping = Bernoulli per ring = Binomial" begin
    rng = Xoshiro(1)
    for (mring, q) in ((27, 0.05), (222, 0.01), (40, 0.6), (10, 1.0))
        n = 200_000
        ks = [length(skip_links(q, mring, rng)) for _ in 1:n]
        kb = [count(rand(rng, mring) .< q) for _ in 1:n]
        @test abs(mean(ks) - mring * q) < 5 * sqrt(mring * q * (1 - q) / n) + 1e-12
        @test abs(var(ks) - mring * q * (1 - q)) < 0.03 * mring * q * (1 - q) + 1e-12
        # chi-square against Binomial(mring, q) over the populated k
        d = Binomial(mring, q)
        kmax = maximum(vcat(ks, kb))
        obs = [count(==(k), ks) for k in 0:kmax]; exp_ = [n * pdf(d, k) for k in 0:kmax]
        sel = exp_ .> 5
        chi2 = sum((obs[sel] .- exp_[sel]) .^ 2 ./ exp_[sel])
        @test q == 1.0 ? all(ks .== mring) : chi2 < quantile(Chisq(max(count(sel) - 1, 1)), 0.999)
        # each index is linked with probability q (no bias to the first or last rings)
        pos = zeros(Int, mring)
        for _ in 1:50_000, j in skip_links(q, mring, rng)
            pos[j] += 1
        end
        @test maximum(abs.(pos ./ 50_000 .- q)) < 6 * sqrt(q * (1 - q) / 50_000) + 1e-12
    end
    # src/Network.jl: one cyclisation against M_r rings of equal length
    A, V, nring, mring, l = 0.20927677484111143, 800.0^3, 20000, 300, 480
    q = 1 - exp(-A * nring * l / V)
    ks = Int[]
    for s in 1:20_000
        b = NetworkBuilder(fill(nring, mring); seed=s)
        ev = CyclisationEvent(0.0, l, l, 0, Int[], nothing)
        process_cyclisation!(b, ev, A, V)
        push!(ks, ev.links_formed)
    end
    @test abs(mean(ks) - mring * q) < 5 * sqrt(mring * q * (1 - q) / length(ks))
end

@testset "DSMC stage 1 = deterministic rate equations" begin
    # rouse.env rates; 2000 precursors of 128 beads in V chosen so that ligation and closure compete
    k1, k2, alpha, nu, beta = 1.0, 0.005274176472242237, 1.0, 0.5, 1.7522299426162582
    nlin, M = 128, 2000
    V = M / 2.0e-4                                    # precursor number density 2e-4
    # deterministic: n_k (k precursors per chain), dn_k/dt = sum_{i+j=k} 1/2 k1 K n_i n_j / V ... in number densities
    K = 40
    Kij = [smoluchowski_kernel(i * nlin, j * nlin; alpha=alpha, nu=nu) for i in 1:K, j in 1:K]
    rc = [cyclisation_rate(k * nlin, k2; nu=nu, beta=beta) for k in 1:K]
    c = zeros(K); c[1] = M / V                        # concentrations
    t, dt, cyc = 0.0, 0.0, 0.0
    tgrid = 10 .^ range(2, 7, length=26); fdet = Float64[]
    for tg in tgrid
        while t < tg
            dt = min(0.002 / maximum(k1 * Kij[1, 1] * sum(c) + rc[1] for _ in 1), tg - t)
            dc = zeros(K)
            for i in 1:K, j in 1:K
                i + j <= K || continue
                r = 0.5 * k1 * Kij[i, j] * c[i] * c[j]
                dc[i] -= r; dc[j] -= r; dc[i + j] += r
            end
            closing = rc .* c
            dc .-= closing
            cyc += dt * sum(closing .* (1:K))
            c .+= dt .* dc; t += dt
        end
        push!(fdet, cyc * V / M)                      # cyclised fraction of the precursor mass
    end
    # stochastic
    trials = 20; fmc = zeros(length(tgrid))
    for s in 1:trials
        ev, _, _ = run_dsmc!(fill(nlin, M), k1, k2; alpha=alpha, nu=nu, beta=beta, box_volume=V, seed=s,
                             max_steps=10^9, adaptive=true)
        cy = [e for e in ev if e isa CyclisationEvent]
        ts = [e.time for e in cy]; cm = cumsum([e.ring_length for e in cy]) ./ (nlin * M)
        for (g, tg) in enumerate(tgrid)
            k = searchsortedlast(ts, tg); fmc[g] += (k == 0 ? 0.0 : cm[k]) / trials
        end
    end
    sel = 0.05 .< fdet .< 0.95
    @test maximum(abs.(fmc[sel] .- fdet[sel])) < 0.02
    println("max |DSMC - ODE| cyclised fraction: ", round(maximum(abs.(fmc[sel] .- fdet[sel])), digits=4))
end

# exact direct-method (Gillespie) simulation of one stage: all pair and closure rates evaluated every event
function ssa_rings(nlin, M, V, k1, k2, alpha, nu, beta, rng)
    L = fill(nlin, M); rings = 0
    while !isempty(L)
        n = length(L)
        rm = [k1 / V * smoluchowski_kernel(L[a], L[b]; alpha=alpha, nu=nu) for a in 1:n for b in a+1:n]
        rc = [cyclisation_rate(q, k2; nu=nu, beta=beta) for q in L]
        tot = sum(rm) + sum(rc); x = rand(rng) * tot
        if x < sum(rc)
            k = findfirst(>=(x), cumsum(rc)); deleteat!(L, k); rings += 1
        else
            x -= sum(rc); m = findfirst(>=(x), cumsum(rm)); c = 0
            for a in 1:n, b in a+1:n
                c += 1
                c == m || continue
                L[a] += L[b]; deleteat!(L, b); break
            end
        end
    end
    return rings
end

@testset "DSMC = exact simulation where long chains merge with short ones" begin
    # alpha = 1: K(n, m n) > K(n, n) for m >= 6, the case in which a bound raised only after rejections is biased
    k1, k2, alpha, nu, beta = 1.0, 0.005274176472242237, 1.0, 0.5, 1.7522299426162582
    nlin, M, V, n = 64, 20, 1.0e5, 20_000
    rng = Xoshiro(3)
    exact = [ssa_rings(nlin, M, V, k1, k2, alpha, nu, beta, rng) for _ in 1:n]
    for adaptive in (false, true)
        mc = [count(e -> e isa CyclisationEvent, run_dsmc!(fill(nlin, M), k1, k2; alpha=alpha, nu=nu, beta=beta,
                    box_volume=V, seed=s, max_steps=10^9, adaptive=adaptive)[1]) for s in 1:n]
        z = (mean(mc) - mean(exact)) / sqrt(var(mc) / n + var(exact) / n)
        println("adaptive=$adaptive: rings DSMC $(round(mean(mc), digits=3)), exact $(round(mean(exact), digits=3)), z = $(round(z, digits=2))")
        @test abs(z) < 4
    end
end
