# DSMC — Particle DSMC Engine for Polymer Growth
#
# Acceptance-rejection particle DSMC for the irreversible Smoluchowski
# equation with cyclisation.  Each linear chain is tracked individually
# (not as a population bucket).  At each step the algorithm picks between
# an annealing (merge) attempt and a cyclisation attempt with probability
# proportional to the current majorant rates, then accepts or rejects
# based on the true rate / majorant ratio.

module DSMC

using Random
using ..PolymerUtils

export Event, MergeEvent, CyclisationEvent, run_dsmc!

# ── Shared event types ────────────────────────────────────────────────

abstract type Event end

struct MergeEvent <: Event
    time::Float64
    length_i::Int
    length_j::Int
    new_length::Int
end

mutable struct CyclisationEvent <: Event
    time::Float64
    linear_length::Int
    ring_length::Int
    links_formed::Int
    linked_ring_ids::Vector{Int}
    ring_id::Union{Int, Nothing}
end

function CyclisationEvent(time::Float64, linear_length::Int, ring_length::Int)
    return CyclisationEvent(time, linear_length, ring_length, 0, Int[], nothing)
end

# ── Engine ────────────────────────────────────────────────────────────

"""
    run_dsmc!(linear_lengths, k1, k2; kwargs...) -> Vector{Event}

Run the particle DSMC until all linear chains have either merged or
cyclised. Merge rates use the concentration k1 * N / V.

Clock: every trial (accepted or rejected) advances time by 1 / R_max, the total majorant rate
(merges + cyclisations), i.e. the mean waiting time of a thinned Gillespie process. This uses no
random numbers, so the event sequence is unchanged by the clock. (Before 2026-10-07 only accepted
merges advanced the clock, which dropped the time of the final cyclisations and gave zero time when
M_lin = 1.)

Returns (events, time_end, time_fracs): the merge/cyclisation records, the time when every linear has
reacted, and the times at which each fraction in `time_fractions` of the linear mass has closed into rings.

`adaptive=true` (for large boxes; default off, so existing results are unchanged): the majorants are
recomputed from the surviving chains each time their number halves (r_max never decreases otherwise, so
the last, longest chains are accepted only once per ~(l/N_lin)^(4nu) trials), and the closure time of the
last chain is drawn directly from its exponential distribution. Both steps are exact.
`beta` (closure exponent, default 2; NaN = 4nu) and `ne` (entanglement crossover, default off): see PolymerUtils.
"""
function run_dsmc!(
    linear_lengths::Vector{Int},
    k1::Float64,
    k2::Float64;
    box_volume::Float64=512000.0,
    alpha::Float64=1.0,
    nu::Float64=0.5,
    seed::Union{Int, Nothing}=nothing,
    max_steps::Int=500000,
    initial_time::Float64=0.0,
    time_fractions::Vector{Float64}=[0.5, 0.8, 0.9, 0.95],
    adaptive::Bool=false,
    beta::Float64=2.0,
    ne::Float64=Inf
)
    rng = seed === nothing ? Random.default_rng() : Random.Xoshiro(seed)

    ntot = length(linear_lengths)
    density = k1 * (Float64(ntot) / box_volume)  # Physical concentration: k1 * (N / V)
    masses = copy(linear_lengths)

    n_chains = ntot
    time = initial_time

    # Initial majorant rate estimates (must be > 0). For alpha >= nu (and ne = Inf) the merge kernel over a box of
    # lengths [lmin, lmax] is largest at a corner, and for alpha > nu it grows for very unequal pairs (with alpha = 1,
    # K(n, m n) > K(n, n) for m >= 6), so the bound is taken over the corners and raised whenever the longest chain
    # grows (see the merge branch); a bound reached only after a rejection would under-sample such merges.
    lmin, lmax = extrema(linear_lengths)
    kcorner(a, b) = max(smoluchowski_kernel(a, a; alpha=alpha, nu=nu, ne=ne),
                        smoluchowski_kernel(a, b; alpha=alpha, nu=nu, ne=ne),
                        smoluchowski_kernel(b, b; alpha=alpha, nu=nu, ne=ne))
    k_max = kcorner(lmin, lmax)
    r_max = cyclisation_rate(linear_lengths[1], k2; nu=nu, beta=beta, ne=ne)
    if k_max == 0.0; k_max = 1e-4; end
    if r_max == 0.0; r_max = 1e-4; end

    total_mass = Float64(sum(linear_lengths))
    cyclised_mass = 0.0
    time_fracs = fill(NaN, length(time_fractions))

    events = Event[]
    steps = 0

    active_indices = collect(1:ntot)
    pos = collect(1:ntot)   # pos[c] = position of chain c in active_indices
    function deactivate!(c)
        p = pos[c]
        c_last = active_indices[end]
        active_indices[p] = c_last
        pos[c_last] = p
        pop!(active_indices)
    end
    n_recompute = ntot

    while n_chains > 0
        if steps >= max_steps
            error("Exceeded max_steps=$max_steps before exhausting linears.")
        end
        steps += 1

        if adaptive
            if n_chains == 1
                k = active_indices[1]
                mk = masses[k]
                time += randexp(rng) / cyclisation_rate(mk, k2; nu=nu, beta=beta, ne=ne)
                cyclised_mass += mk
                for (q, f) in enumerate(time_fractions)
                    if isnan(time_fracs[q]) && cyclised_mass >= f * total_mass - 1e-9
                        time_fracs[q] = time
                    end
                end
                masses[k] = 0
                n_chains = 0
                push!(events, CyclisationEvent(time, mk, mk))
                deactivate!(k)
                break
            elseif 2 * n_chains <= n_recompute
                n_recompute = n_chains
                lmin, lmax = extrema(masses[c] for c in active_indices)    # chains only grow: lmin stays a bound
                r_max = cyclisation_rate(lmin, k2; nu=nu, beta=beta, ne=ne)
                k_max = kcorner(lmin, lmax)
            end
        end

        # Thinned-Gillespie clock: mean waiting time 1 / (total majorant rate) per trial
        R_merge = n_chains > 1 ? n_chains * (n_chains - 1) * (k1 / box_volume) * k_max / 2.0 : 0.0
        time += 1.0 / (R_merge + n_chains * r_max)

        # Branching probability: merge vs cyclise
        p_ann = 0.0
        if n_chains > 1
            p_ann = 1.0 / (1.0 + (2.0 * r_max) / (((n_chains - 1) / box_volume) * k1 * k_max))
        end

        if rand(rng) < p_ann
            # ── Attempt merge ─────────────────────────────────────
            i = rand(rng, active_indices)
            j = rand(rng, active_indices)
            while j == i
                j = rand(rng, active_indices)
            end

            mi = masses[i]
            mj = masses[j]
            k_ij = smoluchowski_kernel(mi, mj; alpha=alpha, nu=nu, ne=ne)

            if k_ij > k_max
                k_max = k_ij
            else
                if rand(rng) < k_ij / k_max
                    masses[j] = mi + mj
                    masses[i] = 0
                    n_chains -= 1
                    push!(events, MergeEvent(time, mi, mj, mi + mj))
                    if mi + mj > lmax                   # keep k_max an upper bound over all current pairs
                        lmax = mi + mj
                        k_max = max(k_max, kcorner(lmin, lmax))
                    end
                    
                    deactivate!(i)
                end
            end
        else
            # ── Attempt cyclisation ───────────────────────────────
            k = rand(rng, active_indices)
            mk = masses[k]
            rmk = cyclisation_rate(mk, k2; nu=nu, beta=beta, ne=ne)

            if rmk > r_max
                r_max = rmk
            else
                if rand(rng) < rmk / r_max
                    cyclised_mass += mk
                    for (q, f) in enumerate(time_fractions)
                        if isnan(time_fracs[q]) && cyclised_mass >= f * total_mass - 1e-9
                            time_fracs[q] = time
                        end
                    end
                    masses[k] = 0
                    n_chains -= 1
                    push!(events, CyclisationEvent(time, mk, mk))
                    
                    deactivate!(k)
                end
            end
        end
    end

    return events, time, time_fracs
end

end
