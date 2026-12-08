module SimulationMC

using Random
using JSON3
using Base.Threads
using ..PolymerUtils
using ..DSMC
using ..Network
using Graphs

export run_single_trial, run_trials_for_system

const FITTED_K1_DEFAULT = 1.0
const FITTED_K2_DEFAULT = 0.01644893718547914   # k2/k1 from the MD stage-1 fit (alpha = 1, beta = 2)
const FITTED_A_DEFAULT = 0.20927677484111143

function first_stage_to_half(fracs::Vector{Float64})::Union{Int, Nothing}
    return findfirst(>=(0.5), fracs)
end

function run_stage!(network::NetworkBuilder, config::Dict, stage::Int, phi_ref::Float64, rng::AbstractRNG, current_time::Float64)
    # Keep the reference monomer density fixed while the ring population grows.
    total_ring_monomers = Float64(sum(network.ring_lengths))
    total_monomers = total_ring_monomers + Float64(config["mlin"] * config["nlin"])
    box_volume = total_monomers / phi_ref
    stage_L = box_volume^(1.0 / 3.0)
    
    linears = fill(config["nlin"], config["mlin"])
    stage_seed = abs(rand(rng, Int))
    events, final_time, frac_times = run_dsmc!(linears, Float64(config["k1"]), Float64(config["k2"]);
                       box_volume=box_volume,
                       alpha=Float64(config["alpha"]), nu=Float64(config["nu"]),
                       beta=Float64(get(config, "beta", 2.0)),
                       seed=stage_seed, max_steps=config["max_steps"], initial_time=current_time)
    n_events = length(events)

    # Track the largest cluster's mass event by event (union-find over rings), to find when the gel mass
    # fraction first reaches 0.5 within this stage and how much of the stage's linear mass had cyclised then.
    n0 = nv(network.graph)
    parent = collect(1:n0)
    cmass = Float64.(network.ring_lengths)
    function findroot(i)
        while parent[i] != i
            parent[i] = parent[parent[i]]
            i = parent[i]
        end
        return i
    end
    for e in edges(network.graph)
        a, b = findroot(src(e)), findroot(dst(e))
        a != b && (parent[a] = b; cmass[b] += cmass[a])
    end
    ring_mass = Float64(sum(network.ring_lengths))
    max_mass = maximum(cmass[i] for i in 1:n0 if findroot(i) == i)
    linear_mass = Float64(config["mlin"] * config["nlin"])
    cyclised = 0.0
    gel_time = NaN
    gel_linear_frac = NaN
    # STOP_FRAC (env, default 1): end the stage once this share of the injected linear mass has cyclised; the
    # linear polymers still open are discarded (removed with the solvent). STOP_FRAC = 1 reproduces the full stage.
    stop_frac = parse(Float64, get(ENV, "STOP_FRAC", "1.0"))

    for event in events
        if event isa CyclisationEvent
            event = process_cyclisation!(network, event, Float64(config["val_A"]), box_volume)
            push!(parent, event.ring_id)
            push!(cmass, Float64(event.ring_length))
            r = event.ring_id
            for t in event.linked_ring_ids
                a, b = findroot(t), findroot(r)
                if a != b
                    parent[a] = b
                    cmass[b] += cmass[a]
                    r = b
                end
            end
            max_mass = max(max_mass, cmass[findroot(event.ring_id)])
            ring_mass += event.ring_length
            cyclised += event.ring_length
            if isnan(gel_time) && max_mass >= 0.5 * ring_mass
                gel_time = event.time
                gel_linear_frac = cyclised / linear_mass
            end
            stop_frac < 1.0 && cyclised >= stop_frac * linear_mass && break
        end
    end

    # node fraction first (callers that unpack 4 or 5 values are unaffected); mass fraction 5th;
    # 6th: stage durations until 50/80/90/95% of the linear mass has cyclised (see DSMC.run_dsmc!);
    # 7th: (time at which the gel mass fraction first reached 0.5 in this stage, share of the stage's
    #       linear mass cyclised at that moment) -- NaN if it was not reached during this stage
    frac, mass_frac = largest_component_fractions(network)
    return frac, stage_L, n_events, final_time, mass_frac, frac_times .- current_time, (gel_time, gel_linear_frac)
end

function run_single_trial(config::Dict{String, Any})::Dict{String, Any}
    rng = Random.Xoshiro(config["seed"])
    
    initial_ring_lengths = fill(config["nring"], config["mring"])
    network = NetworkBuilder(initial_ring_lengths, seed=config["seed"])
    network.rng = rng
    
    stage_fractions = Float64[]
    stage_mass_fractions = Float64[]
    stage_events = Int[]
    stage_box_lengths = Float64[]
    stage_times = Float64[]
    stage_times_q = Dict(q => Float64[] for q in (50, 80, 90, 95))
    stage_gel_times = Union{Nothing, Float64}[]        # first time within each stage the gel mass fraction reached 0.5
    stage_gel_linear_frac = Union{Nothing, Float64}[]  # share of that stage's linear mass cyclised at that moment
    # event_timeline = Dict{String, Any}[]
    
    initial_monomers = Float64(config["mring"] * config["nring"] + config["mlin"] * config["nlin"])
    if initial_monomers <= 0.0
        error("Total monomers must be positive.")
    end
    phi_ref = initial_monomers / (Float64(config["L"])^3)
    
    cumulative_time = 0.0
    cumulative_q = Dict(q => 0.0 for q in (50, 80, 90, 95))
    # We use 1-based indexing for Julia (stage = 1,2,...,n_stages).
    for stage in 1:config["n_stages"]
        frac, stage_L, n_events, cumulative_time, mass_frac, durations, (gtime, gfrac) = run_stage!(network, config, stage, phi_ref, rng, cumulative_time)
        push!(stage_gel_times, isnan(gtime) ? nothing : gtime)       # JSON has no NaN -> null
        push!(stage_gel_linear_frac, isnan(gfrac) ? nothing : gfrac)
        for (q, d) in zip((50, 80, 90, 95), durations)
            cumulative_q[q] += d
            push!(stage_times_q[q], cumulative_q[q])
        end
        push!(stage_fractions, frac)
        push!(stage_mass_fractions, mass_frac)
        push!(stage_box_lengths, stage_L)
        push!(stage_events, n_events)
        push!(stage_times, cumulative_time)
        # append!(event_timeline, event_records)
    end
    
    half_stage = first_stage_to_half(stage_fractions)
    half_stage_mass = first_stage_to_half(stage_mass_fractions)
    
    return Dict{String, Any}(
        "seed" => config["seed"],
        "rates" => Dict("k1" => config["k1"], "k2" => config["k2"], "alpha" => config["alpha"], "nu" => config["nu"],
                        "beta" => isnan(Float64(get(config, "beta", 2.0))) ? 4 * config["nu"] : config["beta"]),
        "largest_component_fraction" => stage_fractions,
        "stages_to_half" => half_stage,
        "largest_component_mass_fraction" => stage_mass_fractions,
        "stages_to_half_mass" => half_stage_mass,
        "stage_times" => stage_times,          # every linear reacted (corrected clock, 2026-10-07)
        # cumulative time if each stage lasted until 50/80/90/95% of the linear mass had cyclised
        "stage_times_50" => stage_times_q[50],
        "stage_times_80" => stage_times_q[80],
        "stage_times_90" => stage_times_q[90],
        "stage_times_95" => stage_times_q[95],
        # time within each stage at which the gel mass fraction first reached 0.5 (NaN if not), and the
        # share of that stage's linear mass already cyclised then; use the entry of stage stages_to_half_mass
        "stage_gel_times" => stage_gel_times,
        "stage_gel_linear_frac" => stage_gel_linear_frac,
        "box_lengths" => stage_box_lengths,
        "events_per_stage" => stage_events
        # "event_timeline" => event_timeline # Omitted to save massive disk space
        # "degree_distribution" => degree_distribution(network) # uncomment if needed, but omitted to save space
    )
end

function run_trials_for_system(sys_cfg::Dict{String, Any}; trials::Int=100, n_stages::Int=100, k1::Float64=FITTED_K1_DEFAULT, k2::Float64=FITTED_K2_DEFAULT, alpha::Float64=0.5, nu::Float64=0.5, beta::Float64=NaN, val_A::Float64=FITTED_A_DEFAULT, max_steps::Int=1000000)::Vector{Dict{String, Any}}
    
    config_base = Dict{String, Any}(
        "L" => sys_cfg["L"],
        "mring" => sys_cfg["mring"],
        "nring" => sys_cfg["nring"],
        "mlin" => sys_cfg["mlin"],
        "nlin" => sys_cfg["nlin"],
        "k1" => k1,
        "k2" => k2,
        "alpha" => alpha,
        "nu" => nu,
        "beta" => beta,
        "val_A" => val_A,
        "max_steps" => max_steps,
        "n_stages" => n_stages
    )
    
    results = Vector{Dict{String, Any}}(undef, trials)
    
    # Dynamic scheduling helps when some trials gel much earlier than others.
    @threads :dynamic for t in 1:trials
        config = copy(config_base)
        config["seed"] = 42 + t * 1337
        results[t] = run_single_trial(config)
    end
    
    return results
end

end
