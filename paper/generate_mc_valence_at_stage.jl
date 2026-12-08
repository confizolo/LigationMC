# The 16 L=80 reference systems with the paper rates (defaults, paper/rouse_b2.env) and fixed seeds,
# up to a fixed stage STAGE, independent of gelation, and record ring valences there.
# Usage: julia --project=src paper/generate_mc_valence_at_stage.jl [STAGE]   (default 20); output in $OUT_DIR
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
const STAGE = isempty(ARGS) ? 20 : parse(Int, ARGS[1])
const N_TRIALS = 200

const REF_SYSTEMS = [
    (27, 1024, 1, 160), (27, 1024, 2, 128), (27, 1024, 3, 96), (27, 1024, 6, 64),
    (42, 768, 1, 160),  (42, 768, 2, 128),  (42, 768, 3, 96),  (42, 768, 6, 64),
    (78, 512, 1, 160),  (78, 512, 2, 128),  (78, 512, 3, 96),  (78, 512, 6, 64),
    (222, 256, 1, 160), (222, 256, 2, 128), (222, 256, 3, 96), (222, 256, 6, 64)
]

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
    for stage in 1:STAGE
        _, _, _, cumulative_time = SimulationMC.run_stage!(network, cfg, stage, phi_ref, rng, cumulative_time)
    end
    g = network.graph
    return [degree(g, v) for v in 1:mring], [degree(g, v) for v in (mring + 1):nv(g)]
end

out_csv = joinpath(get(ENV, "OUT_DIR", pwd()), "mc_valence_at_stage$(STAGE)_$(MODEL_TAG).csv")
open(out_csv, "w") do io
    println(io, "Nring,Nlin,type,valence,trial")
    for (mring, nring, mlin, nlin) in REF_SYSTEMS
        t0 = time()
        results = Vector{Tuple{Vector{Int}, Vector{Int}}}(undef, N_TRIALS)
        @threads :dynamic for t in 1:N_TRIALS
            seed = 100000 * nring + 1000 * nlin + t * 37 + 11
            results[t] = run_trial(mring, nring, mlin, nlin, seed)
        end
        for t in 1:N_TRIALS
            dp, dc = results[t]
            for k in dp
                println(io, "$nring,$nlin,Primary Ring,$k,$t")
            end
            for k in dc
                println(io, "$nring,$nlin,Cyclised Ring,$k,$t")
            end
        end
        flush(io)
        @printf("Finished Nring=%4d Nlin=%3d in %.1f s\n", nring, nlin, time() - t0)
    end
end
println("Saved $out_csv")
