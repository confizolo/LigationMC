# Fast multi-stage gelation scan (extends stage1_boundary_scan.jl). Each stage adds M_lin fresh linears; their
# joining / closing (DSMC) does not depend on the rings, so the new-ring lengths of every stage are generated once per
# (N_lin, trial) and reused for every N_ring. As in the MC, the box grows each stage to keep the monomer density fixed,
# V_k = L^3 (R + k M) / (R + M) with R = M_ring N_ring and M = M_lin N_lin; the DSMC of stage k runs in V_k evaluated
# at the middle of the N_ring range (V_k depends only weakly on N_ring), the linking uses the exact V_k.
# A new ring of length l links each existing ring of length n with probability 1 - exp(-A n l / V_k).
# Output per (N_lin, N_ring): mean gelation stage (mass fraction >= 0.5) and number of trials gelled within MAX_STAGES.
# Usage: julia -t N vis/multistage_boundary_scan.jl L CCSR CCSL TRIALS MAX_STAGES NLIN_MIN:STEP:MAX NRING_MIN:STEP:MAX OUT
include(joinpath(@__DIR__, "..", "src", "PolymerUtils.jl"))
include(joinpath(@__DIR__, "..", "src", "DSMC.jl"))
include(joinpath(@__DIR__, "rate_env.jl"))
using .PolymerUtils, .DSMC, Base.Threads, Random

const A = 0.20927677484111143
rng_of(s) = (a = parse.(Int, split(s, ":")); a[1]:a[2]:a[3])
L, ccsr, ccsl = parse(Float64, ARGS[1]), parse(Float64, ARGS[2]), parse(Float64, ARGS[3])
trials, smax = parse(Int, ARGS[4]), parse(Int, ARGS[5])
nlins, nrings = rng_of(ARGS[6]), rng_of(ARGS[7]); out = ARGS[8]
counts(nr, nl) = calculate_polymer_numbers(ccsr, ccsl, L, RG_RING_128, RG_LINEAR_128, nr, nl)

function find!(p, i)
    while p[i] != i
        p[i] = p[p[i]]; i = p[i]
    end
    return i
end

# first stage at which the largest component holds >= half of all ring mass (0 if not within smax)
function gel_stage(stages::Vector{Vector{Int}}, nring::Int, mring::Int, M::Float64, rng)
    flat = reduce(vcat, stages)
    R = Float64(mring * nring)
    ntot = mring + sum(length, stages)
    p = collect(1:ntot); mass = zeros(ntot); mass[1:mring] .= nring
    big = Float64(nring); tot = R
    function unite!(a, b)
        ra, rb = find!(p, a), find!(p, b)
        ra == rb && return
        p[ra] = rb; mass[rb] += mass[ra]; big = max(big, mass[rb])
    end
    nxt = mring
    for (k, ls) in enumerate(stages)
        V = L^3 * (R + k * M) / (R + M)
        first_new = mring + 1
        for l in ls
            nxt += 1; mass[nxt] = l; big = max(big, Float64(l)); tot += l
            q = 1 - exp(-A * nring * l / V)                 # primaries: Binomial(mring, q) by geometric skipping
            j = 0; lq = log1p(-q)
            while q > 0
                j += q >= 1 ? 1 : 1 + floor(Int, log(rand(rng)) / lq)
                j > mring && break
                unite!(nxt, j)
            end
            for t in first_new:nxt-1                         # earlier new rings (this and previous stages)
                rand(rng) < 1 - exp(-A * flat[t - mring] * l / V) && unite!(nxt, t)
            end
        end
        big >= 0.5 * tot && return k
    end
    return 0
end

open(out, "w") do io
    println(io, "L,ccsr,ccsl,nlin,mlin,nring,mring,trials,max_stages,mean_stage,n_gelled")
    nr_mid = nrings[cld(length(nrings), 2)]
    for nlin in nlins
        mlin = counts(128, nlin)[2]
        mlin == 0 && continue
        M = Float64(mlin * nlin); Rmid = Float64(counts(nr_mid, 128)[1] * nr_mid)
        lens = Vector{Vector{Vector{Int}}}(undef, trials)
        @threads :dynamic for s in 1:trials
            lens[s] = [begin
                           ev, _, _ = run_dsmc!(fill(nlin, mlin), K1, K2; RATE_KW..., box_volume=L^3 * (Rmid + k * M) / (Rmid + M),
                                                seed=100_000 * nlin + 100 * s + k, max_steps=10^12)
                           [e.ring_length for e in ev if e isa CyclisationEvent]
                       end for k in 1:smax]
        end
        for nring in nrings
            mring = counts(nring, 128)[1]
            st = zeros(Int, trials)
            @threads :dynamic for s in 1:trials
                st[s] = gel_stage(lens[s], nring, mring, M, Xoshiro(7 * s + nring))
            end
            g = filter(>(0), st)
            println(io, "$L,$ccsr,$ccsl,$nlin,$mlin,$nring,$mring,$trials,$smax,$(isempty(g) ? NaN : sum(g) / length(g)),$(length(g))")
        end
        flush(io)
    end
end
