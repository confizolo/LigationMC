# Stage-1 kinetics only (linear chains joining / closing; no ring network): how do the times to cyclise
# 50/80/90/95/100% of the linear mass grow with box size at fixed concentration?
# Usage: julia -t N vis/stage1_tail_scan.jl NLIN MLIN_AT_L80 OUT_CSV L1 L2 ... (trials per L set below)
include(joinpath(@__DIR__, "..", "src", "PolymerUtils.jl"))
include(joinpath(@__DIR__, "..", "src", "DSMC.jl"))
include(joinpath(@__DIR__, "rate_env.jl"))
using .DSMC, Base.Threads

nlin, m80 = parse(Int, ARGS[1]), parse(Float64, ARGS[2])   # m80: linears per L=80 box (may be fractional)
out = ARGS[3]
Ls = parse.(Float64, ARGS[4:end])
open(out, "w") do io
    println(io, "nlin,L,mlin,trial,t50,t80,t90,t95,t_end,longest_ring_linears")
    for L in Ls
        n = max(1, round(Int, m80 * (L / 80)^3))
        trials = haskey(ENV, "S1_TRIALS") ? parse(Int, ENV["S1_TRIALS"]) : (n > 20000 ? 24 : 48)
        res = Vector{Any}(undef, trials)
        @threads :dynamic for s in 1:trials
            ev, tend, tq = run_dsmc!(fill(nlin, n), K1, K2; RATE_KW..., box_volume=L^3, seed=10_000 + s,
                                     max_steps=10^12)
            longest = maximum(e.ring_length for e in ev if e isa CyclisationEvent) ÷ nlin
            res[s] = (tq, tend, longest)
        end
        for (s, (tq, tend, longest)) in enumerate(res)
            println(io, "$nlin,$L,$n,$s,$(tq[1]),$(tq[2]),$(tq[3]),$(tq[4]),$tend,$longest")
        end
        flush(io)
        println("N_lin=$nlin L=$L M_lin=$n done"); flush(stdout)
    end
end
