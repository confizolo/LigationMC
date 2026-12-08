# src/

| File | Content |
|---|---|
| `PolymerUtils.jl` | Rates: ligation kernel `k1 K(i,j)`, closure `k2 q^-β`; polymer numbers from concentrations; `RESULTS_DIR` (env `LIGMC_RESULTS_DIR`, default `results`). |
| `DSMC.jl` | Particle DSMC for one stage (ligation and cyclisation events, majorants, time). |
| `Network.jl` | Ring graph; largest-component fractions by ring number and by mass. |
| `Simulation.jl` | Staged protocol: injection, box rescaling, linking of each cyclised ring, gel detection; optional `STOP_FRAC`. |
| `SweepGelation.jl` | Command-line sweep over (N_ring, N_lin); writes `results_all.json` per system. `julia --project=src src/SweepGelation.jl --help`. |

Paper parameters: `../paper/rouse_b2.env` (see the top-level README). The CLI defaults are not the paper model.
