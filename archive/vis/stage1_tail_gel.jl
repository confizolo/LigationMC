# Does the tail of stage 1 (the last, longest cycles) matter for gelation? One DSMC run per trial gives the cycles in
# the order they close; the ring network is grown in that order with the scanner's linking rule
# (vis/stage1_boundary_scan.jl) and the largest-component mass fraction (over primaries + ALL linear mass, so
# uncyclised linear mass counts as sol) is recorded when 50/80/90/95/99% of the linear mass has cyclised, just before
# the last cycle closes, and at the end. Also the end value without the longest cycle.
# Usage: julia -t N vis/stage1_tail_gel.jl L CCSR CCSL TRIALS NLIN NRING1,NRING2,... OUT_CSV   (rates from rate_env.jl)
include(joinpath(@__DIR__, "..", "src", "PolymerUtils.jl"))
include(joinpath(@__DIR__, "..", "src", "DSMC.jl"))
include(joinpath(@__DIR__, "rate_env.jl"))
using .PolymerUtils, .DSMC, Base.Threads, Random

const A = 0.20927677484111143
L, ccsr, ccsl = parse(Float64, ARGS[1]), parse(Float64, ARGS[2]), parse(Float64, ARGS[3])
trials, nlin = parse(Int, ARGS[4]), parse(Int, ARGS[5])
nrings = parse.(Int, split(ARGS[6], ",")); out = ARGS[7]
V = L^3
const FRACS = [0.5, 0.8, 0.9, 0.95, 0.99]

function find!(p, i)
    while p[i] != i
        p[i] = p[p[i]]; i = p[i]
    end
    return i
end

# grow the network cycle by cycle; return the largest-component fraction at each checkpoint (indices into ls)
function gel_trace(ls::Vector{Int}, nring::Int, mring::Int, checks::Vector{Int}, rng)
    n = mring + length(ls)
    p = collect(1:n); mass = vcat(fill(Float64(nring), mring), Float64.(ls))
    tot = mring * nring + sum(ls)
    big = Float64(nring)
    unite!(a, b) = (ra = find!(p, a); rb = find!(p, b);
                    ra != rb && (p[ra] = rb; mass[rb] += mass[ra]; big = max(big, mass[rb])))
    want = Set(checks); at = Dict{Int,Float64}()
    for (k, l) in enumerate(ls)
        i = mring + k
        big = max(big, Float64(l))
        q = 1 - exp(-A * nring * l / V)
        if q > 0
            j = 0; lq = log1p(-q)
            while true
                j += q >= 1 ? 1 : 1 + floor(Int, log(rand(rng)) / lq)
                j > mring && break
                unite!(i, j)
            end
        end
        for k2 in 1:k-1
            rand(rng) < 1 - exp(-A * ls[k2] * l / V) && unite!(i, mring + k2)
        end
        k in want && (at[k] = big / tot)
    end
    return [at[k] for k in checks]
end

mlin = calculate_polymer_numbers(ccsr, ccsl, L, RG_RING_128, RG_LINEAR_128, 128, nlin)[2]
open(out, "w") do io
    println(io, "model_k2,alpha,beta,L,nlin,mlin,nring,mring,trial,n_cycles,last_len,longest_len,t50,t90,t_end,",
            join(["f_$(Int(100f))" for f in FRACS], ","), ",f_before_last,f_end,f_end_no_longest")
    for s in 1:trials
        ev, tend, _ = run_dsmc!(fill(nlin, mlin), K1, K2; RATE_KW..., box_volume=V, seed=1000 * nlin + s, max_steps=10^12)
        cyc = [e for e in ev if e isa CyclisationEvent]
        ls = [e.ring_length for e in cyc]; ts = [e.time for e in cyc]
        cm = cumsum(ls) ./ (nlin * mlin)
        checks = vcat([findfirst(>=(f), cm) for f in FRACS], length(ls) - 1, length(ls))
        ilong = argmax(ls)
        rows = Vector{String}(undef, length(nrings))
        @threads :dynamic for r in eachindex(nrings)
            nring = nrings[r]
            mring = calculate_polymer_numbers(ccsr, ccsl, L, RG_RING_128, RG_LINEAR_128, nring, 128)[1]
            g = gel_trace(ls, nring, mring, checks, Xoshiro(7 * s + nring))
            # same linking draws are not reproducible without the longest cycle; use a fresh stream
            g2 = gel_trace(deleteat!(copy(ls), ilong), nring, mring, [length(ls) - 1], Xoshiro(7 * s + nring))
            rows[r] = join(Any[K2, ALPHA, isnan(BETA) ? 4NU : BETA, L, nlin, mlin, nring, mring, s, length(ls),
                               ls[end] ÷ nlin, ls[ilong] ÷ nlin, ts[checks[1]], ts[checks[3]], tend, g..., g2[1]], ",")
        end
        foreach(x -> println(io, x), rows); flush(io)
        println("trial $s: $(length(ls)) cycles, last $(ls[end] ÷ nlin), longest $(ls[ilong] ÷ nlin) precursors"); flush(stdout)
    end
end
