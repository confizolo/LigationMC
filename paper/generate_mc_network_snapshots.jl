# Replay one sweep trial (same seed and code path as SimulationMC.run_single_trial) and write the ring
# network after each of the first N_STAGES stages, for network renders.
# Usage: julia generate_mc_network_snapshots.jl L MRING NRING MLIN NLIN TRIAL N_STAGES OUT_DIR
const ROOT_DIR = dirname(@__DIR__)
include(joinpath(ROOT_DIR, "src/PolymerUtils.jl"))
include(joinpath(ROOT_DIR, "src/DSMC.jl"))
include(joinpath(ROOT_DIR, "src/Network.jl"))
include(joinpath(ROOT_DIR, "src/Simulation.jl"))
using .PolymerUtils, .DSMC, .Network, .SimulationMC, Graphs, Random

L, mring, nring, mlin, nlin, trial, n_stages = parse(Float64, ARGS[1]), parse.(Int, ARGS[2:7])...
out_dir = ARGS[8]
mkpath(out_dir)

cfg = Dict{String, Any}("L" => L, "mring" => mring, "nring" => nring, "mlin" => mlin, "nlin" => nlin,
                        "k1" => parse(Float64, get(ENV, "K1", "1.0")), "k2" => parse(Float64, get(ENV, "K2", "0.01644893718547914")),
                        "alpha" => parse(Float64, get(ENV, "ALPHA", "1.0")), "nu" => parse(Float64, get(ENV, "NU", "0.5")),
                        "beta" => parse(Float64, get(ENV, "BETA", "2.0")),   # rates from the model env file (source ../6_LigMC/rouse_b2.env)
                        "val_A" => 0.20927677484111143, "max_steps" => 10_000_000_000,
                        "seed" => 42 + trial * 1337)              # seed scheme of run_trials_for_system
rng = Random.Xoshiro(cfg["seed"])
network = NetworkBuilder(fill(nring, mring), seed=cfg["seed"])
network.rng = rng
phi_ref = Float64(mring * nring + mlin * nlin) / L^3
t = 0.0
for stage in 1:n_stages
    global t
    frac, _, _, t, mass_frac = SimulationMC.run_stage!(network, cfg, stage, phi_ref, rng, t)
    open(joinpath(out_dir, "stage$(stage)_rings.csv"), "w") do io
        println(io, "id,length,primary")
        for (i, len) in enumerate(network.ring_lengths)
            println(io, "$(i - 1),$len,$(i <= mring ? 1 : 0)")
        end
    end
    open(joinpath(out_dir, "stage$(stage)_links.csv"), "w") do io
        println(io, "a,b")
        for e in edges(network.graph)
            println(io, "$(src(e) - 1),$(dst(e) - 1)")
        end
    end
    println("stage $stage: rings=$(nv(network.graph)) links=$(ne(network.graph)) node_frac=$(round(frac, digits=4)) mass_frac=$(round(mass_frac, digits=4))")
end
