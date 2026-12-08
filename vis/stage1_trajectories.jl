# Stage-1 trajectories: number of linear chains, linear mass left, largest linear chain vs time.
const ROOT = "/storage/datastore-personal/s2469797/main/olympic_gels/6_LigMC"
include(joinpath(ROOT, "src", "PolymerUtils.jl")); include(joinpath(ROOT, "src", "DSMC.jl"))
include(joinpath(@__DIR__, "rate_env.jl"))
using .PolymerUtils, .DSMC, Base.Threads
nlin = parse(Int, ARGS[1]); Ls = parse.(Float64, split(ARGS[2], ",")); trials = parse(Int, ARGS[3])
tgrid = 10 .^ range(2, 13, length=221)
open(joinpath(ROOT, "sweep_boxsize_traj", "traj_nl$(nlin).csv"), "w") do io
  println(io, "L,mlin,trial,t,n_chains,mass_left,lmax_linear")
  for L in Ls
    mlin = calculate_polymer_numbers(5.0, 0.05, L, RG_RING_128, RG_LINEAR_128, 128, nlin)[2]
    out = Vector{String}(undef, trials)
    @threads for s in 1:trials
      ev, tend, _ = run_dsmc!(fill(nlin, mlin), K1, K2; RATE_KW..., box_volume=L^3, seed=1000*nlin+s, max_steps=10^12)
      cnt = Dict(nlin => mlin); n = mlin; mass = nlin*mlin; mx = nlin; gi = 1; buf = IOBuffer()
      rm!(l) = (cnt[l] -= 1; cnt[l] == 0 && delete!(cnt, l))
      for e in ev
        while gi <= length(tgrid) && tgrid[gi] < e.time
          println(buf, "$L,$mlin,$s,$(tgrid[gi]),$n,$(mass/(nlin*mlin)),$mx"); gi += 1
        end
        if e isa MergeEvent
          rm!(e.length_i); rm!(e.length_j); cnt[e.new_length] = get(cnt, e.new_length, 0) + 1
          mx = max(mx, e.new_length); n -= 1
        else
          rm!(e.linear_length); n -= 1; mass -= e.linear_length
          mx = isempty(cnt) ? 0 : (haskey(cnt, mx) ? mx : maximum(keys(cnt)))
        end
      end
      while gi <= length(tgrid)
        println(buf, "$L,$mlin,$s,$(tgrid[gi]),0,0.0,0"); gi += 1
      end
      out[s] = String(take!(buf))
    end
    foreach(x -> print(io, x), out); flush(io)
  end
end
