include("src/PolymerUtils.jl")
include("src/DSMC.jl")
include("src/Network.jl")
include("src/Simulation.jl")

using .SimulationMC
using .PolymerUtils
using Statistics

const REF_SYSTEMS = [
    (27, 1024, 1, 160),
    (27, 1024, 2, 128),
    (27, 1024, 3, 96),
    (27, 1024, 6, 64),
    (42, 768, 1, 160),
    (42, 768, 2, 128),
    (42, 768, 3, 96),
    (42, 768, 6, 64),
    (78, 512, 1, 160),
    (78, 512, 2, 128),
    (78, 512, 3, 96),
    (78, 512, 6, 64),
    (222, 256, 1, 160),
    (222, 256, 2, 128),
    (222, 256, 3, 96),
    (222, 256, 6, 64)
]

const MD_GEL_POINTS = [
    18.6667, 11.3333, 11.0000, 16.6667,
    20.3333, 17.3333, 19.3333, 18.6667,
    28.0000, 22.6667, 24.6667, 19.0000,
    43.3333, 26.3333, 29.0000, 32.6667
]

const CANDIDATES = [
    ("Alpha=0.5, nu=0.40, k2=0.0154", 0.5, 0.40, 0.01539),
    ("Phys Opt (a=0.51, nu=0.40, k2=0.0147)", 0.5104, 0.40, 0.014696),
    ("Prev Joint (a=0.5, nu=0.5, k2=0.1156)", 0.5, 0.50, 0.115598),
    ("Old Baseline (a=1.0, nu=0.5, k2=0.01557)", 1.0, 0.50, 0.01557)
]

println("Starting benchmark across 16 systems...")

for (cname, alpha, nu, k2) in CANDIDATES
    mc_means = Float64[]
    for (mring, nring, mlin, nlin) in REF_SYSTEMS
        sys_cfg = Dict{String, Any}(
            "L" => 80.0,
            "mring" => mring,
            "nring" => nring,
            "mlin" => mlin,
            "nlin" => nlin
        )
        res = run_trials_for_system(sys_cfg, trials=100, k1=1.0, k2=k2, alpha=alpha, nu=nu, val_A=0.20927677484111143)
        stages = [Float64(r["stages_to_half"]) for r in res if r["stages_to_half"] !== nothing]
        push!(mc_means, mean(stages))
    end
    diffs = mc_means .- MD_GEL_POINTS
    mae = mean(abs.(diffs))
    rmse = sqrt(mean(diffs.^2))
    println("Candidate: ", cname, " -> MAE: ", round(mae, digits=3), ", RMSE: ", round(rmse, digits=3))
end
