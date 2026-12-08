module PolymerUtils

export RESULTS_DIR, REFERENCE_N, RG_RING_128, RG_LINEAR_128
export calculate_polymer_numbers, smoluchowski_kernel, cyclisation_rate

const RESULTS_DIR = "/storage/cmstore02/groups/TAPLab/fconforto-projects/fconforto-olympic-gels-mc"

# Default Rg values from MD equilibration of 128-monomer chains.
const REFERENCE_N = 128
const RG_RING_128 = 9.9     # Rg of a 128-monomer ring polymer [σ]
const RG_LINEAR_128 = 14.0  # Rg of a 128-monomer linear polymer [σ]

"""
Compute `(mr, ml)`: ring and linear counts from c/c* constraints.

The geometric argument is:
1. Scale reference `Rg` as `sqrt(N/128)`.
2. Approximate each polymer as an occupied sphere of volume `(4/3)πRg^3`.
3. Compute overlap concentration counts from `V_box / V_polymer`.
4. Multiply by requested concentration factors `ccsr` and `ccsl`.
"""
function calculate_polymer_numbers(
    ccsr::Float64,
    ccsl::Float64,
    L::Float64 = 200.0,
    Rgr_base::Float64 = RG_RING_128,
    Rgl_base::Float64 = RG_LINEAR_128,
    Nr::Int = 1024,
    Nl::Int = 128
)::Tuple{Int, Int}
    rgr_scaled = Rgr_base * sqrt(Nr / 128.0)
    rgl_scaled = Rgl_base * sqrt(Nl / 128.0)

    v_box = L^3
    v_polymer_ring = (4.0 / 3.0) * pi * (rgr_scaled^3)
    v_polymer_linear = (4.0 / 3.0) * pi * (rgl_scaled^3)

    mrc = v_box / v_polymer_ring
    mlc = v_box / v_polymer_linear

    mr = floor(Int, mrc * ccsr)
    ml = floor(Int, mlc * ccsl)
    return (mr, ml)
end

# Optional entanglement crossover (off by default, ne = Inf): above ne monomers the mobility follows reptation,
# i^-alpha -> ne^(2-alpha) i^-2, and closure follows the disengagement time, q^-beta -> ne^(3-beta) q^-3
# (both continuous at ne).
mobility(i::Int, alpha::Float64, ne::Float64) =
    i <= ne ? Float64(i)^(-alpha) : ne^(2.0 - alpha) * Float64(i)^(-2.0)

function smoluchowski_kernel(i::Int, j::Int; alpha::Float64=0.5, nu::Float64=0.5, ne::Float64=Inf)::Float64
    # Pair kernel used for merge propensity a_ij = k1 * n_i * n_j * K(i,j).
    isinf(ne) && return (Float64(i)^(-alpha) + Float64(j)^(-alpha)) * (Float64(i)^nu + Float64(j)^nu)
    return (mobility(i, alpha, ne) + mobility(j, alpha, ne)) * (Float64(i)^nu + Float64(j)^nu)
end

function cyclisation_rate(length::Int, k2::Float64; nu::Float64=0.5, beta::Float64=NaN, ne::Float64=Inf)::Float64
    # Larger chains cyclise more slowly: k2 q^-beta, with beta = 4 nu unless given.
    b = isnan(beta) ? 4.0 * nu : beta
    length <= ne && return k2 * (Float64(length)^(-b))
    return k2 * ne^(3.0 - b) * Float64(length)^(-3.0)
end

end
