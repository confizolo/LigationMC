# Stage-1 cyclised-ring size distribution from the MC (DSMC) code itself: for each N_lin (with the M_lin of
# the L=80 reference systems) run the stage-1 linear population N_TRIALS times and record how many linears
# end up in each ring (m = ring length / N_lin). Box volume = L^3 at stage 1.
# Usage: julia generate_mc_stage1_ring_sizes.jl K2 OUT_CSV [N_TRIALS]
const ROOT_DIR = dirname(@__DIR__)
include(joinpath(ROOT_DIR, "src/PolymerUtils.jl"))
include(joinpath(ROOT_DIR, "src/DSMC.jl"))
using .PolymerUtils, .DSMC, Random

k2 = parse(Float64, ARGS[1])
out = ARGS[2]
n_trials = length(ARGS) >= 3 ? parse(Int, ARGS[3]) : 20000
const SYSTEMS = [(64, 6), (96, 3), (128, 2), (160, 1)]   # (N_lin, M_lin) at L = 80
open(out, "w") do io
    println(io, "nlin,mlin,trial,m")
    for (nlin, mlin) in SYSTEMS
        for t in 1:n_trials
            events, _ = run_dsmc!(fill(nlin, mlin), 1.0, k2; box_volume=80.0^3, alpha=parse(Float64, get(ENV, "ALPHA", "1.0")),
                                  nu=parse(Float64, get(ENV, "NU", "0.5")), beta=parse(Float64, get(ENV, "BETA", "2.0")),
                                  seed=1000 * nlin + t, max_steps=10_000_000)
            for e in events
                e isa CyclisationEvent && println(io, "$nlin,$mlin,$t,$(div(e.ring_length, nlin))")
            end
        end
    end
end
println("Saved $out")
