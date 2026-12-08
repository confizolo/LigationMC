# Stage-1 kinetics vs box size at fixed concentration (no ring network), with the adaptive-majorant DSMC so that
# large boxes are affordable. Per run: times to close 50/80/90/95/100% of the linear mass, the longest cycle,
# and the linear mass still open at fixed times (the open-chain plateau).
# Usage: [K2=.. ALPHA=.. BETA=.. NE=..] julia -t N vis/boxsize_convergence.jl NLIN MLIN_AT_L80 OUT_CSV TRIALS L1 L2 ...
#   env DSMC_ADAPTIVE=0 switches back to the original majorants (validation); default 1.
include(joinpath(@__DIR__, "..", "src", "PolymerUtils.jl"))
include(joinpath(@__DIR__, "..", "src", "DSMC.jl"))
using .DSMC, Base.Threads

nlin, m80 = parse(Int, ARGS[1]), parse(Float64, ARGS[2])
out, trials = ARGS[3], parse(Int, ARGS[4])
Ls = parse.(Float64, ARGS[5:end])
adaptive = get(ENV, "DSMC_ADAPTIVE", "1") == "1"
# rate parameters (defaults = paper model, paper/rouse_b2.env): env K1, K2, ALPHA, NU, BETA (closure exponent; default 4 NU), NE
K1 = parse(Float64, get(ENV, "K1", "1.0")); K2 = parse(Float64, get(ENV, "K2", "0.01644893718547914"))
ALPHA = parse(Float64, get(ENV, "ALPHA", "1.0")); NU = parse(Float64, get(ENV, "NU", "0.5"))
BETA = parse(Float64, get(ENV, "BETA", "2.0")); NE = parse(Float64, get(ENV, "NE", "Inf"))
TOPEN = [1e6, 1e7, 1e8, 1e9]
open(out, "w") do io
    println(io, "nlin,L,mlin,trial,adaptive,t50,t80,t90,t95,t_end,longest_ring_linears,",
            join(["open_$(round(Int, log10(t)))" for t in TOPEN], ","), ",wall_s")
    for L in Ls
        n = max(1, round(Int, m80 * (L / 80)^3))
        res = Vector{Any}(undef, trials)
        @threads :dynamic for s in 1:trials
            w = time()
            ev, tend, tq = run_dsmc!(fill(nlin, n), K1, K2; box_volume=L^3, seed=10_000 + s, max_steps=10^13,
                                     adaptive=adaptive, alpha=ALPHA, nu=NU, beta=BETA, ne=NE)
            longest = maximum(e.ring_length for e in ev if e isa CyclisationEvent) ÷ nlin
            closed = [sum((e.ring_length for e in ev if e isa CyclisationEvent && e.time <= t); init=0)
                      for t in TOPEN]
            res[s] = (tq, tend, longest, 1 .- closed ./ (n * nlin), time() - w)
        end
        for (s, (tq, tend, longest, op, w)) in enumerate(res)
            println(io, "$nlin,$L,$n,$s,$(Int(adaptive)),$(tq[1]),$(tq[2]),$(tq[3]),$(tq[4]),$tend,$longest,",
                    join(op, ","), ",$(round(w, digits=2))")
        end
        flush(io)
        println("N_lin=$nlin L=$L M_lin=$n done, median wall $(round(sort([r[5] for r in res])[cld(trials, 2)], digits=1)) s")
        flush(stdout)
    end
end
