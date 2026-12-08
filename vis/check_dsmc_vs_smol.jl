# Cross-check: particle DSMC (src/DSMC.jl, rates of src/PolymerUtils.jl) vs the deterministic generalised
# Smoluchowski equation of taplab/dna-ligation (exEuler_smoluchowski.m), same kernel and closure term,
# lengths in monomers. Explicit Euler as in the MATLAB file, with a small dt.
include(joinpath(@__DIR__, "..", "src", "PolymerUtils.jl")); include(joinpath(@__DIR__, "..", "src", "DSMC.jl"))
using .PolymerUtils, .DSMC, Statistics
function main()
k1, k2, α, ν, β = 1.0, 0.01644893718547914, 1.0, 0.5, 2.0
N, M, V = 64, 4000, 4000 / 0.002          # 4000 chains at number density 2e-3 (MD-like linear concentration)
tgrid = [10.0^x for x in 1:0.25:5]
# --- DSMC: number of linear chains and cyclised mass fraction on tgrid, mean over runs
nruns = 20
nl = zeros(length(tgrid)); fc = zeros(length(tgrid))
for s in 1:nruns
    ev, _, _ = run_dsmc!(fill(N, M), k1, k2; box_volume=V, alpha=α, nu=ν, beta=β, seed=s, max_steps=10^9)
    n = M; c = 0.0; j = 1
    for e in ev
        while j <= length(tgrid) && e.time > tgrid[j]; nl[j] += n; fc[j] += c; j += 1; end
        n -= 1
        e isa CyclisationEvent && (c += e.ring_length / (N * M))
    end
    while j <= length(tgrid); nl[j] += n; fc[j] += c; j += 1; end
end
nl ./= nruns; fc ./= nruns
# --- Smoluchowski (MATLAB scheme): n[k] = density of linear chains of k precursors
K = 120; Lk = N .* (1:K)
Kij = [k1 * (Lk[i]^-α + Lk[j]^-α) * (Lk[i]^ν + Lk[j]^ν) for i in 1:K, j in 1:K]
cyc = k2 .* Lk .^ (-β)
n = zeros(K); n[1] = M / V; r = 0.0; t = 0.0; dt = 0.5
sm = Tuple{Float64,Float64}[]; j = 1
while j <= length(tgrid)
    if t >= tgrid[j]; push!(sm, (sum(n) * V, r / (N * M / V))); j += 1; continue; end
    gain = zeros(K)
    for i in 1:K, l in 1:K-i; gain[i+l] += 0.5 * Kij[i, l] * n[i] * n[l]; end
    loss = n .* (Kij * n)
    dc = cyc .* n
    r += dt * sum(dc .* Lk)
    n = n .+ dt .* (gain .- loss .- dc)
    t += dt
end
println(" t        n_lin DSMC   n_lin Smol    f_cyc DSMC  f_cyc Smol")
for (i, tt) in enumerate(tgrid)
    println(rpad(round(tt, sigdigits=3), 9), rpad(round(nl[i], digits=1), 13), rpad(round(sm[i][1], digits=1), 14),
            rpad(round(fc[i], digits=4), 12), round(sm[i][2], digits=4))
end
println("max |Δ n_lin|/M = ", round(maximum(abs.(nl .- first.(sm))) / M, digits=4),
        ", max |Δ f_cyc| = ", round(maximum(abs.(fc .- last.(sm))), digits=4))

end
main()
