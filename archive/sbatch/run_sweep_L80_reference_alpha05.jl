include("src/PolymerUtils.jl")
include("src/DSMC.jl")
include("src/Network.jl")
include("src/Simulation.jl")

using .SimulationMC
using .PolymerUtils
using JSON3
using Dates

const K1_FIT = 1.0
const K2_FIT = 0.092264
const ALPHA_FIT = 0.5
const NU_FIT = 0.5
const VAL_A_FIT = 0.20927677484111143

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

function main()
    out_dir = length(ARGS) > 0 ? ARGS[1] : "sweep_L80_alpha05"
    task_id_str = length(ARGS) > 1 ? ARGS[2] : get(ENV, "SGE_TASK_ID", "")
    
    selected_systems = REF_SYSTEMS
    if !isempty(task_id_str)
        tid = parse(Int, task_id_str)
        if 1 <= tid <= length(REF_SYSTEMS)
            selected_systems = [REF_SYSTEMS[tid]]
            println("Running single task $tid for system: ", selected_systems[1])
        end
    end

    mkpath(out_dir)

    for (mring, nring, mlin, nlin) in selected_systems
        sys_name = "L80.0_mring$(mring)_nring$(nring)_mlin$(mlin)_nlin$(nlin)"
        sys_dir = joinpath(out_dir, sys_name)
        mkpath(sys_dir)
        
        res_file = joinpath(sys_dir, "results_all.json")
        if isfile(res_file)
            println("Skipping already computed system: $sys_name")
            continue
        end

        println("$(now()) - Starting simulation for $sys_name (1000 trials)...")
        sys_cfg = Dict{String, Any}(
            "L" => 80.0,
            "mring" => mring,
            "nring" => nring,
            "mlin" => mlin,
            "nlin" => nlin
        )

        trials = SimulationMC.run_trials_for_system(
            sys_cfg;
            trials=1000,
            n_stages=100,
            k1=K1_FIT,
            k2=K2_FIT,
            alpha=ALPHA_FIT,
            nu=NU_FIT,
            val_A=VAL_A_FIT
        )

        open(res_file, "w") do io
            JSON3.pretty(io, Dict("trials" => trials))
        end
        println("$(now()) - Finished and saved $sys_name")
    end
end

main()
