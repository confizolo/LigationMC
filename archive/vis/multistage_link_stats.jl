# Per-stage link statistics for the fast multi-stage scan (same model as multistage_boundary_scan.jl: the new-ring
# lengths of every stage come from one DSMC run per (N_lin, trial, stage) in V_k evaluated at the middle N_ring, the
# linking uses the exact V_k = L^3 (R + k M) / (R + M); a new ring of length l links each existing ring of length n
# with probability 1 - exp(-A n l / V_k), first to the primaries, then to the earlier new rings in creation order).
# Per stage k (all quantities per primary ring, i.e. divided by M_ring, averaged over trials):
#   frac        largest-component mass fraction at the end of stage k
#   threaded    share of primary rings threaded by >= 1 new ring (cumulative)
#   merges      decrease during stage k of the number of clusters that contain primary rings
#   links_prim / links_old / links_same   links made by stage-k rings to primaries / rings of earlier stages /
#               earlier rings of stage k
#   prod_prim / prod_old / prod_same      'productive' links: links that join two different clusters, beyond the
#               first such link of each new ring (which only attaches the ring); by target type
#   prod_giant  productive links made by the largest ring of stage k
#   active      stage-k rings with >= 1 primary link;  ncyc  number of stage-k rings
# The split of productive links by target type depends on the order in which targets are tried (primaries first).
# Usage: julia -t N vis/multistage_link_stats.jl L CCSR CCSL TRIALS MAX_STAGES NLIN_MIN:STEP:MAX NRING1,NRING2,... OUT
include(joinpath(@__DIR__, "..", "src", "PolymerUtils.jl"))
include(joinpath(@__DIR__, "..", "src", "DSMC.jl"))
include(joinpath(@__DIR__, "rate_env.jl"))
using .PolymerUtils, .DSMC, Base.Threads, Random

const A = 0.20927677484111143
const KEYS = (:frac, :threaded, :merges, :links_prim, :links_old, :links_same, :prod_prim, :prod_old, :prod_same,
              :prod_giant, :active, :ncyc)
rng_of(s) = (a = parse.(Int, split(s, ":")); a[1]:a[2]:a[3])
L, ccsr, ccsl = parse(Float64, ARGS[1]), parse(Float64, ARGS[2]), parse(Float64, ARGS[3])
trials, smax = parse(Int, ARGS[4]), parse(Int, ARGS[5])
nlins, nrings = rng_of(ARGS[6]), parse.(Int, split(ARGS[7], ",")); out = ARGS[8]
counts(nr, nl) = calculate_polymer_numbers(ccsr, ccsl, L, RG_RING_128, RG_LINEAR_128, nr, nl)

function find!(p, i)
    while p[i] != i
        p[i] = p[p[i]]; i = p[i]
    end
    return i
end

# smax x length(KEYS) matrix of per-stage statistics for one trial
function stage_stats(stages::Vector{Vector{Int}}, nring::Int, mring::Int, M::Float64, rng)
    flat = reduce(vcat, stages)
    R = Float64(mring * nring)
    ntot = mring + length(flat)
    p = collect(1:ntot); mass = zeros(ntot); mass[1:mring] .= nring
    big = Float64(nring); tot = R
    threaded = falses(mring)
    S = zeros(length(stages), length(KEYS))
    ncl_prev = mring
    nxt = mring
    for (k, ls) in enumerate(stages)
        V = L^3 * (R + k * M) / (R + M)
        first_stage = nxt + 1                                # first ring of stage k
        igiant = isempty(ls) ? 0 : first_stage - 1 + argmax(ls)
        s = view(S, k, :)
        for l in ls
            nxt += 1; mass[nxt] = l; big = max(big, Float64(l)); tot += l
            attached = false; hitp = false
            # target class: 1 primary, 2 earlier stage, 3 same stage
            function link!(j, cls)
                s[3 + cls] += 1
                ra, rb = find!(p, nxt), find!(p, j)
                ra == rb && return
                if attached
                    s[6 + cls] += 1
                    nxt == igiant && (s[10] += 1)
                end
                attached = true
                p[ra] = rb; mass[rb] += mass[ra]; big = max(big, mass[rb])
            end
            q = 1 - exp(-A * nring * l / V)                  # primaries: Binomial(mring, q) by geometric skipping
            j = 0; lq = log1p(-q)
            while q > 0
                j += q >= 1 ? 1 : 1 + floor(Int, log(rand(rng)) / lq)
                j > mring && break
                link!(j, 1); threaded[j] = true; hitp = true
            end
            hitp && (s[11] += 1)
            for t in mring+1:nxt-1                           # earlier new rings (previous stages, then this stage)
                rand(rng) < 1 - exp(-A * flat[t - mring] * l / V) && link!(t, t < first_stage ? 2 : 3)
            end
        end
        ncl = length(Set(find!(p, j) for j in 1:mring))
        s[1] = big / tot; s[2] = count(threaded) / mring; s[3] = (ncl_prev - ncl) / mring
        s[4:11] ./= mring; s[12] = length(ls)
        ncl_prev = ncl
    end
    return S
end

open(out, "w") do io
    println(io, "L,ccsr,ccsl,nlin,mlin,nring,mring,trials,stage,", join(KEYS, ","))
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
            res = Vector{Matrix{Float64}}(undef, trials)
            @threads :dynamic for s in 1:trials
                res[s] = stage_stats(lens[s], nring, mring, M, Xoshiro(7 * s + nring))
            end
            avg = sum(res) ./ trials
            for k in 1:smax
                println(io, "$L,$ccsr,$ccsl,$nlin,$mlin,$nring,$mring,$trials,$k,", join(avg[k, :], ","))
            end
        end
        flush(io)
    end
end
