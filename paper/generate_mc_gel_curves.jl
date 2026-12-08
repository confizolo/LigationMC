# Largest-component mass and node fraction at every stage for the 16 L=80 reference systems,
# paper rates (defaults, paper/rouse_b2.env), fixed seeds. The MD gel point is defined by the
# mass fraction reaching 0.5, so MC gel stages should be derived from mass_frac here.
# Usage: julia --project=src paper/generate_mc_gel_curves.jl [MAX_STAGE]   (default 80); output in $OUT_DIR
const SCRIPT_DIR = @__DIR__
const ROOT_DIR = dirname(SCRIPT_DIR)

include(joinpath(ROOT_DIR, "src/PolymerUtils.jl"))
include(joinpath(ROOT_DIR, "src/DSMC.jl"))
include(joinpath(ROOT_DIR, "src/Network.jl"))
include(joinpath(ROOT_DIR, "src/Simulation.jl"))

using .PolymerUtils, .DSMC, .Network, .SimulationMC, Graphs, Random, Base.Threads, Printf

const K1_FIT = 1.0
# rates from env (defaults = paper model, paper/rouse_b2.env); MODEL_TAG names the output (default rouse_b2)
const K2_FIT = parse(Float64, get(ENV, "K2", "0.01644893718547914"))
const ALPHA_FIT = parse(Float64, get(ENV, "ALPHA", "1.0"))
const NU_FIT = parse(Float64, get(ENV, "NU", "0.5"))
const BETA_FIT = parse(Float64, get(ENV, "BETA", "2.0"))
const MODEL_TAG = get(ENV, "MODEL_TAG", "rouse_b2")
const VAL_A_FIT = 0.20927677484111143
const MAX_STAGE = isempty(ARGS) ? 80 : parse(Int, ARGS[1])
const N_TRIALS = 200

const SYSTEMS = [
    (27, 1024, 1, 160), (27, 1024, 2, 128), (27, 1024, 3, 96), (27, 1024, 6, 64),
    (42, 768, 1, 160),  (42, 768, 2, 128),  (42, 768, 3, 96),  (42, 768, 6, 64),
    (78, 512, 1, 160),  (78, 512, 2, 128),  (78, 512, 3, 96),  (78, 512, 6, 64),
    (222, 256, 1, 160), (222, 256, 2, 128), (222, 256, 3, 96), (222, 256, 6, 64)
]

function lcc_mass_fraction(network::NetworkBuilder)
    cc = connected_components(network.graph)
    return maximum(sum(network.ring_lengths[c]) for c in cc) / sum(network.ring_lengths)
end

function run_trial(mring, nring, mlin, nlin, seed)
    cfg = Dict{String, Any}(
        "L" => 80.0, "mring" => mring, "nring" => nring, "mlin" => mlin, "nlin" => nlin,
        "k1" => K1_FIT, "k2" => K2_FIT, "alpha" => ALPHA_FIT, "nu" => NU_FIT, "beta" => BETA_FIT,
        "val_A" => VAL_A_FIT, "max_steps" => 1000000, "seed" => seed
    )
    rng = Random.Xoshiro(seed)
    network = NetworkBuilder(fill(nring, mring), seed=seed)
    network.rng = rng
    phi_ref = Float64(mring * nring + mlin * nlin) / (80.0^3)
    cumulative_time = 0.0
    mass = Float64[]
    node = Float64[]
    for stage in 1:MAX_STAGE
        frac, _, _, cumulative_time = SimulationMC.run_stage!(network, cfg, stage, phi_ref, rng, cumulative_time)
        push!(node, frac)
        push!(mass, lcc_mass_fraction(network))
    end
    return mass, node
end

out_csv = joinpath(get(ENV, "OUT_DIR", pwd()), "mc_gel_curves_$(MODEL_TAG).csv")
open(out_csv, "w") do io
    println(io, "Nring,Nlin,trial,stage,mass_frac,node_frac")
    for (mring, nring, mlin, nlin) in SYSTEMS
        t0 = time()
        results = Vector{Tuple{Vector{Float64}, Vector{Float64}}}(undef, N_TRIALS)
        @threads :dynamic for t in 1:N_TRIALS
            seed = 100000 * nring + 1000 * nlin + t * 37 + 11
            results[t] = run_trial(mring, nring, mlin, nlin, seed)
        end
        for t in 1:N_TRIALS
            mass, node = results[t]
            for s in 1:MAX_STAGE
                println(io, "$nring,$nlin,$t,$s,$(mass[s]),$(node[s])")
            end
        end
        flush(io)
        @printf("Finished Nring=%4d Nlin=%3d in %.1f s\n", nring, nlin, time() - t0)
    end
end
println("Saved $out_csv")
