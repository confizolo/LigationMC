# Fast stage-1 gelation scan. The stage-1 linear kinetics (joining / closing) do not depend on the rings, so one
# DSMC run per trial gives the new-ring lengths for a given (N_lin, M_lin); the ring network is then built for every
# N_ring with the MC's own linking rule (new ring of length l links each existing ring of length n with probability
# 1 - exp(-A n l / V); new rings link to primaries and to earlier new rings). Within a stage the largest-component
# mass only grows, so "gels at stage 1" = mass fraction at the end of stage 1 >= 0.5.
# Usage: julia -t N vis/stage1_boundary_scan.jl L CCSR CCSL TRIALS NLIN_MIN:STEP:MAX NRING_MIN:STEP:MAX OUT_CSV
include(joinpath(@__DIR__, "..", "src", "PolymerUtils.jl"))
include(joinpath(@__DIR__, "..", "src", "DSMC.jl"))
using .PolymerUtils, .DSMC, Base.Threads, Random

const A = 0.20927677484111143
rng_of(s) = (a = parse.(Int, split(s, ":")); a[1]:a[2]:a[3])
L, ccsr, ccsl = parse(Float64, ARGS[1]), parse(Float64, ARGS[2]), parse(Float64, ARGS[3])
trials = parse(Int, ARGS[4]); nlins, nrings = rng_of(ARGS[5]), rng_of(ARGS[6]); out = ARGS[7]
# rate parameters (defaults = current model): env K1, K2, ALPHA, NU, BETA (closure exponent; default 4 NU), NE,
# DSMC_ADAPTIVE (default 0 here, so existing scans are reproduced exactly)
K1 = parse(Float64, get(ENV, "K1", "1.0")); K2 = parse(Float64, get(ENV, "K2", "0.177065"))
ALPHA = parse(Float64, get(ENV, "ALPHA", "0.5")); NU = parse(Float64, get(ENV, "NU", "0.5"))
BETA = parse(Float64, get(ENV, "BETA", "NaN")); NE = parse(Float64, get(ENV, "NE", "Inf"))
ADAPTIVE = get(ENV, "DSMC_ADAPTIVE", "0") == "1"
V = L^3

function find!(p, i)
    while p[i] != i
        p[i] = p[p[i]]; i = p[i]
    end
    return i
end

# end-of-stage-1 largest-component mass fraction for given new-ring lengths
function gel_fraction(ls::Vector{Int}, nring::Int, mring::Int, rng)
    n = mring + length(ls)
    p = collect(1:n); mass = vcat(fill(Float64(nring), mring), Float64.(ls))
    unite!(a, b) = (ra = find!(p, a); rb = find!(p, b); ra != rb && (p[ra] = rb; mass[rb] += mass[ra]))
    for (k, l) in enumerate(ls)
        i = mring + k
        q = 1 - exp(-A * nring * l / V)                    # to each primary ring
        nk = 0                                              # Binomial(mring, q) by geometric skipping
        if q > 0
            j = 0
            lq = log1p(-q)
            while true
                j += q >= 1 ? 1 : 1 + floor(Int, log(rand(rng)) / lq)
                j > mring && break
                unite!(i, j)
            end
        end
        for k2 in 1:k-1                                     # to earlier new rings
            rand(rng) < 1 - exp(-A * ls[k2] * l / V) && unite!(i, mring + k2)
        end
    end
    tot = sum(mass[r] for r in 1:n if find!(p, r) == r)
    return maximum(mass[r] for r in 1:n if find!(p, r) == r) / tot
end

open(out, "w") do io
    println(io, "L,ccsr,ccsl,nlin,mlin,nring,mring,trials,p_gel1,mean_frac1")
    for nlin in nlins
        mlin = calculate_polymer_numbers(ccsr, ccsl, L, RG_RING_128, RG_LINEAR_128, 128, nlin)[2]
        mlin == 0 && continue
        lens = Vector{Vector{Int}}(undef, trials)
        @threads :dynamic for s in 1:trials
            ev, _, _ = run_dsmc!(fill(nlin, mlin), K1, K2; box_volume=V, seed=1000 * nlin + s, max_steps=10^12,
                                    alpha=ALPHA, nu=NU, beta=BETA, ne=NE, adaptive=ADAPTIVE)
            lens[s] = [e.ring_length for e in ev if e isa CyclisationEvent]
        end
        for nring in nrings
            mring = calculate_polymer_numbers(ccsr, ccsl, L, RG_RING_128, RG_LINEAR_128, nring, 128)[1]
            fr = zeros(trials)
            @threads :dynamic for s in 1:trials
                fr[s] = gel_fraction(lens[s], nring, mring, Xoshiro(7 * s + nring))
            end
            println(io, "$L,$ccsr,$ccsl,$nlin,$mlin,$nring,$mring,$trials,$(count(>=(0.5), fr) / trials),$(sum(fr) / trials)")
        end
        flush(io)
    end
end
