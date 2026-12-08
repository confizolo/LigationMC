# Weight-average length of the new rings formed in stage 1 (linears join before closing), in units of N_lin,
# as a function of N_lin and the linear concentration. Usage: julia -t N vis/stage1_cycle_lengths.jl L CCSL TRIALS NLIN_MIN:STEP:MAX OUT
include(joinpath(@__DIR__, "..", "src", "PolymerUtils.jl"))
include(joinpath(@__DIR__, "..", "src", "DSMC.jl"))
include(joinpath(@__DIR__, "rate_env.jl"))
using .PolymerUtils, .DSMC, Base.Threads
L, ccsl, trials = parse(Float64, ARGS[1]), parse(Float64, ARGS[2]), parse(Int, ARGS[3])
a = parse.(Int, split(ARGS[4], ":")); nlins = a[1]:a[2]:a[3]
open(ARGS[5], "w") do io
    println(io, "L,ccsl,nlin,mlin,trials,n_cycles,lw_over_nlin,ln_over_nlin")
    for nlin in nlins
        mlin = calculate_polymer_numbers(5.0, ccsl, L, RG_RING_128, RG_LINEAR_128, 128, nlin)[2]
        res = Vector{Tuple{Float64, Float64, Float64}}(undef, trials)
        @threads :dynamic for s in 1:trials
            ev, _, _ = run_dsmc!(fill(nlin, mlin), K1, K2; RATE_KW..., box_volume=L^3, seed=1000 * nlin + s, max_steps=10^12)
            l = Float64[e.ring_length for e in ev if e isa CyclisationEvent]
            res[s] = (length(l), sum(abs2, l) / sum(l), sum(l) / length(l))
        end
        m(i) = sum(r[i] for r in res) / trials
        println(io, "$L,$ccsl,$nlin,$mlin,$trials,$(m(1)),$(m(2) / nlin),$(m(3) / nlin)"); flush(io)
    end
end
