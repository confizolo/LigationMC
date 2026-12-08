#!/usr/bin/env python3
"""
Fit k2 to minimize the difference in the monomer ring population fraction P(m=1)
between DSMC and the empirical Stage 1 MD data across Nlin in [64, 96, 128].
"""

import json
import numpy as np
from scipy.optimize import minimize_scalar

# Stage 1 MD empirical targets for ring population fraction P(m=1):
# For Nlin=64 (Mlin=6): 78.6% - 81.3% (weighted target ~ 0.795)
# For Nlin=96 (Mlin=3): ~ 0.860 - 0.890 (weighted target ~ 0.870)
# For Nlin=128 (Mlin=2): ~ 0.870 - 0.920
TARGETS = {
    64: (6, 0.795, 0.50),   # (Mlin, target P(m=1), weight)
    96: (3, 0.870, 0.30),
    128: (2, 0.880, 0.20)
}

def simulate_pmf(k2, nlin, mlin, alpha=0.5, nu=0.5, k1=1.0, box_volume=512000.0, n_trials=30000, seed=42):
    rng = np.random.default_rng(seed)
    counts = {}
    for _ in range(n_trials):
        masses = [nlin] * mlin
        n_chains = mlin
        k_max = (nlin**(-alpha) + nlin**(-alpha)) * (nlin**nu + nlin**nu)
        r_max = k2 * (nlin**(-4.0 * nu))
        while n_chains > 0:
            p_ann = 1.0 / (1.0 + (2.0 * r_max) / (((n_chains - 1) / box_volume) * k1 * k_max)) if n_chains > 1 else 0.0
            if rng.random() < p_ann:
                active = [i for i, m in enumerate(masses) if m > 0]
                i = rng.choice(active)
                j = rng.choice([x for x in active if x != i])
                mi, mj = masses[i], masses[j]
                k_ij = (mi**(-alpha) + mj**(-alpha)) * (mi**nu + mj**nu)
                if k_ij > k_max:
                    k_max = k_ij
                elif rng.random() < k_ij / k_max:
                    masses[j] = mi + mj
                    masses[i] = 0
                    n_chains -= 1
            else:
                active = [i for i, m in enumerate(masses) if m > 0]
                k = rng.choice(active)
                mk = masses[k]
                rmk = k2 * (mk**(-4.0 * nu))
                if rmk > r_max:
                    r_max = rmk
                elif rng.random() < rmk / r_max:
                    masses[k] = 0
                    n_chains -= 1
                    counts[mk] = counts.get(mk, 0) + 1
    tot = sum(counts.values())
    return counts.get(nlin, 0) / tot if tot > 0 else 0.0

def objective(k2):
    total_loss = 0.0
    for nl, (ml, target, w) in TARGETS.items():
        sim_p1 = simulate_pmf(k2, nl, ml)
        total_loss += w * (sim_p1 - target)**2
    print(f"k2 = {k2:.6f} -> Loss = {total_loss:.6e}")
    return total_loss

def main():
    print("Fitting k2 to Stage 1 Monomer Ring Populations...")
    # Bounded scalar minimization
    res = minimize_scalar(objective, bounds=(0.08, 0.25), method='bounded', options={'xatol': 1e-4, 'maxiter': 25})
    best_k2 = float(res.x)
    print(f"\nOptimization Finished! Optimal k2 = {best_k2:.6f}")
    
    # Evaluate at best k2
    print("\nSimulated Monomer Fractions at Optimal k2:")
    results = {}
    for nl, (ml, target, w) in TARGETS.items():
        p1 = simulate_pmf(best_k2, nl, ml, n_trials=50000)
        results[nl] = p1
        print(f"  Nlin={nl}: Simulated P(m=1) = {p1:.4f} (Target MD: {target:.4f})")
        
    out_json = '/storage/datastore-personal/s2469797/main/olympic_gels/6_LigMC/parameters/fitted_k1_k2_monomer_optimized.json'
    with open(out_json, 'w') as fp:
        json.dump({
            "k1": 1.0,
            "k2": best_k2,
            "alpha": 0.5,
            "nu": 0.5,
            "fitted_monomer_fractions": results,
            "method": "Stage1MonomerOptimization"
        }, fp, indent=2)
    print(f"Saved parameters to {out_json}")

if __name__ == '__main__':
    main()
