# Stage-1 gel mass fraction f1 and phi_C = share of the cycle (linear) mass in the largest component, for every
# N_ring, from the dumped stage-1 cycle lengths (vis/stage1_dump_cycles.jl; same DSMC seeds as stage1_boundary_scan.jl).
# Linking rule as in the MC: a new ring of length l links each existing ring of length n with probability
# 1 - exp(-A n l / V), to the primaries and to the earlier new rings.
# Usage: julia -t N vis/stage1_phi_scan.jl L CCSR CCSL CYCLES_CSV NRING_MIN:STEP:MAX OUT_CSV
include(joinpath(@__DIR__, "..", "src", "PolymerUtils.jl"))
using .PolymerUtils, Base.Threads, Random

const A = 0.20927677484111143
L, ccsr, ccsl = parse(Float64, ARGS[1]), parse(Float64, ARGS[2]), parse(Float64, ARGS[3])
a = parse.(Int, split(ARGS[5], ":")); nrings = a[1]:a[2]:a[3]; out = ARGS[6]
V = L^3

function find!(p, i)
    while p[i] != i
        p[i] = p[p[i]]; i = p[i]
    end
    return i
end

# (largest-component mass fraction, share of cycle mass in the largest component)
function stats(ls::Vector{Int}, nring::Int, mring::Int, rng)
    n = mring + length(ls)
    p = collect(1:n); mass = vcat(fill(Float64(nring), mring), Float64.(ls)); cm = vcat(zeros(mring), Float64.(ls))
    unite!(a, b) = (ra = find!(p, a); rb = find!(p, b); ra != rb && (p[ra] = rb; mass[rb] += mass[ra]; cm[rb] += cm[ra]))
    for (k, l) in enumerate(ls)
        i = mring + k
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
    end
    roots = [r for r in 1:n if find!(p, r) == r]
    big = roots[argmax(mass[roots])]
    return mass[big] / sum(mass[roots]), cm[big] / sum(ls)
end

lines = readlines(ARGS[4])[2:end]
nlin, mlin = parse.(Int, split(lines[1], ",")[1:2])
lens = [parse.(Int, split(split(s, ",")[4])) for s in lines]
trials = length(lens)
open(out, "w") do io
    println(io, "L,ccsr,ccsl,nlin,mlin,nring,mring,trials,mean_frac1,phi_c")
    for nring in nrings
        mring = calculate_polymer_numbers(ccsr, ccsl, L, RG_RING_128, RG_LINEAR_128, nring, 128)[1]
        r = Vector{Tuple{Float64, Float64}}(undef, trials)
        @threads :dynamic for s in 1:trials
            r[s] = stats(lens[s], nring, mring, Xoshiro(7 * s + nring))
        end
        println(io, "$L,$ccsr,$ccsl,$nlin,$mlin,$nring,$mring,$trials,$(sum(first, r) / trials),$(sum(last, r) / trials)")
        flush(io)
    end
end
