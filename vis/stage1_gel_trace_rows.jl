# Stage-1 kinetics at fixed N_lin for several N_ring rows: one DSMC run per trial (shared by all rows), the ring
# network grown in closing order with the scanner's linking rule (as vis/stage1_gel_trace.jl). On a log time grid
# (MC units) per trial and row: linear-mass fraction cyclised, linear-mass fraction ligated (precursors that took part
# in at least one ligation), and gel mass fraction (largest component over primaries + all linear mass).
# Usage: julia -t N vis/stage1_gel_trace_rows.jl L CCSR CCSL TRIALS NLIN NRING1,NRING2,... OUT_CSV  (rates from rate_env.jl)
include(joinpath(@__DIR__, "..", "src", "PolymerUtils.jl"))
include(joinpath(@__DIR__, "..", "src", "DSMC.jl"))
include(joinpath(@__DIR__, "rate_env.jl"))
using .PolymerUtils, .DSMC, Base.Threads, Random

const A = 0.20927677484111143
L, ccsr, ccsl = parse(Float64, ARGS[1]), parse(Float64, ARGS[2]), parse(Float64, ARGS[3])
trials, nlin = parse(Int, ARGS[4]), parse(Int, ARGS[5])
nrings = parse.(Int, split(ARGS[6], ",")); out = ARGS[7]
V = L^3

function find!(p, i)
    while p[i] != i
        p[i] = p[p[i]]; i = p[i]
    end
    return i
end

# largest-component mass fraction after each cycle closes
function gel_after_each(ls::Vector{Int}, nring::Int, mring::Int, tot::Float64, rng)
    n = mring + length(ls)
    p = collect(1:n); mass = vcat(fill(Float64(nring), mring), Float64.(ls))
    big = Float64(nring); f = similar(ls, Float64)
    unite!(a, b) = (ra = find!(p, a); rb = find!(p, b);
                    ra != rb && (p[ra] = rb; mass[rb] += mass[ra]; big = max(big, mass[rb])))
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
        f[k] = big / tot
    end
    return f
end

mlin = calculate_polymer_numbers(ccsr, ccsl, L, RG_RING_128, RG_LINEAR_128, 128, nlin)[2]
mrings = [calculate_polymer_numbers(ccsr, ccsl, L, RG_RING_128, RG_LINEAR_128, nr, 128)[1] for nr in nrings]
tg = 10 .^ range(3, 12, length=181)
M = nlin * mlin
open(out, "w") do io
    println(io, "L,nlin,mlin,nring,mring,trial,t,cyclised,ligated,gel")
    for s in 1:trials
        ev, tend, _ = run_dsmc!(fill(nlin, mlin), K1, K2; RATE_KW..., box_volume=V, seed=1000 * nlin + s, max_steps=10^12)
        cyc = [e for e in ev if e isa CyclisationEvent]
        ls = [e.ring_length for e in cyc]; ts = [e.time for e in cyc]
        cm = cumsum(ls) ./ M
        mer = [e for e in ev if e isa MergeEvent]
        tm = [e.time for e in mer]
        lm = cumsum([nlin * ((e.length_i == nlin) + (e.length_j == nlin)) for e in mer]) ./ M
        fs = Vector{Vector{Float64}}(undef, length(nrings))
        @threads for r in eachindex(nrings)
            fs[r] = gel_after_each(ls, nrings[r], mrings[r], Float64(mrings[r] * nrings[r] + M), Xoshiro(7 * s + nrings[r]))
        end
        for r in eachindex(nrings)
            for t in tg
                k = searchsortedlast(ts, t); km = searchsortedlast(tm, t)
                println(io, "$L,$nlin,$mlin,$(nrings[r]),$(mrings[r]),$s,$t,$(k == 0 ? 0.0 : cm[k]),",
                        "$(km == 0 ? 0.0 : lm[km]),$(k == 0 ? 0.0 : fs[r][k])")
                t > tend && break
            end
        end
        flush(io)
        s % 10 == 0 && (println("trial $s, t_end $tend"); flush(stdout))
    end
end
