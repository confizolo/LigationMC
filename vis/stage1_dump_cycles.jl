# Dump the stage-1 new-ring (cycle) lengths, one line per trial, with the same DSMC seeds as stage1_boundary_scan.jl
# (so the lengths are exactly those behind its gel fractions). Output: nlin,mlin,trial,"l1 l2 ...".
# Usage: julia -t N vis/stage1_dump_cycles.jl L CCSR CCSL TRIALS NLIN_MIN:STEP:MAX OUT
include(joinpath(@__DIR__, "..", "src", "PolymerUtils.jl"))
include(joinpath(@__DIR__, "..", "src", "DSMC.jl"))
using .PolymerUtils, .DSMC, Base.Threads
L, ccsr, ccsl, trials = parse(Float64, ARGS[1]), parse(Float64, ARGS[2]), parse(Float64, ARGS[3]), parse(Int, ARGS[4])
a = parse.(Int, split(ARGS[5], ":")); nlins = a[1]:a[2]:a[3]
# rate parameters (defaults = current model): env K1, K2, ALPHA, NU, BETA (closure exponent; default 4 NU), NE,
# DSMC_ADAPTIVE (default 0 here, so existing scans are reproduced exactly)
K1 = parse(Float64, get(ENV, "K1", "1.0")); K2 = parse(Float64, get(ENV, "K2", "0.177065"))
ALPHA = parse(Float64, get(ENV, "ALPHA", "0.5")); NU = parse(Float64, get(ENV, "NU", "0.5"))
BETA = parse(Float64, get(ENV, "BETA", "NaN")); NE = parse(Float64, get(ENV, "NE", "Inf"))
ADAPTIVE = get(ENV, "DSMC_ADAPTIVE", "0") == "1"
open(ARGS[6], "w") do io
    println(io, "nlin,mlin,trial,lengths")
    for nlin in nlins
        mlin = calculate_polymer_numbers(ccsr, ccsl, L, RG_RING_128, RG_LINEAR_128, 128, nlin)[2]
        lens = Vector{Vector{Int}}(undef, trials)
        @threads :dynamic for s in 1:trials
            ev, _, _ = run_dsmc!(fill(nlin, mlin), K1, K2; box_volume=L^3, seed=1000 * nlin + s, max_steps=10^12,
                                    alpha=ALPHA, nu=NU, beta=BETA, ne=NE, adaptive=ADAPTIVE)
            lens[s] = [e.ring_length for e in ev if e isa CyclisationEvent]
        end
        for s in 1:trials
            println(io, "$nlin,$mlin,$s,", join(lens[s], " "))
        end
        flush(io)
    end
end
