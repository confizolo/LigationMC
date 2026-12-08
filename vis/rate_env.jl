# Rate parameters from the environment; defaults = the original model (alpha = nu = 1/2, beta = 4 nu, k2 = 0.177065),
# so scans reproduce the existing data exactly. Env: K1, K2, ALPHA, NU, BETA (closure exponent, NaN = 4 NU), NE,
# DSMC_ADAPTIVE (0/1). Splat RATE_KW into run_dsmc!.
const K1 = parse(Float64, get(ENV, "K1", "1.0")); const K2 = parse(Float64, get(ENV, "K2", "0.177065"))
const ALPHA = parse(Float64, get(ENV, "ALPHA", "0.5")); const NU = parse(Float64, get(ENV, "NU", "0.5"))
const BETA = parse(Float64, get(ENV, "BETA", "NaN")); const NE = parse(Float64, get(ENV, "NE", "Inf"))
const ADAPTIVE = get(ENV, "DSMC_ADAPTIVE", "0") == "1"
const RATE_KW = (alpha=ALPHA, nu=NU, beta=BETA, ne=NE, adaptive=ADAPTIVE)
