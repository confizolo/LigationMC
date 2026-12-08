# LigationMC

Monte Carlo model of the staged assembly of Olympic gels. At each stage, reactive linear polymers ligate and cyclise in a solution of rings. Every cyclising polymer links to the existing rings, and the ring network is tracked until gelation.
This is the model of the paper on the progressive construction of Olympic gels (main text, Eq. 1 and Fig. 3A–C; SI, section "Monte Carlo model").

## Model

- **Ligation.** Linear polymers of lengths i and j ligate with rate (k1/V) K(i,j), where K(i,j) = (i^-α + j^-α)(i^ν + j^ν).
- **Cyclisation.** A linear polymer of length q closes with rate k2 q^-β.
- **Integration.** The kinetics are integrated with a particle direct-simulation Monte Carlo scheme (`src/DSMC.jl`). It uses running majorants and acceptance–rejection, and time advances with the thinned Gillespie clock.
- **Linking.** A linear polymer of length l that cyclises links independently to every existing ring of length n, primary or cyclised, with probability 1 − exp(−a n l / V), where a = 0.20928 σ³.
- **Stages.** Each stage injects the same linear polymers and rescales the box to keep the monomer density fixed (`src/Simulation.jl`).
- **Gel point.** The gel is the largest connected component of the ring network. The gel point is the first stage at which it holds half of the ring mass.

Paper parameters (Rouse rates), in `paper/rouse_b2.env`:

| Parameter | Value | Source |
|---|---|---|
| k1 | 1 (MC time unit; 16.2 σ³/τ in MD, so 1/k1 = 0.062 τ) | maximum-likelihood fit of the MD stage-1 events (`vis/md_event_rates.py`, `vis/fit_rates.py` → `md_rates/fit_rates.json`) |
| k2/k1 | 1.6449e-2 | same fit |
| α, ν, β | 1, 1/2, 2 | Rouse dynamics, ideal chains |
| a | 0.20928 σ³ | linking constant (`FITTED_A_DEFAULT` in `src/Simulation.jl`) |

The command-line defaults of `src/SweepGelation.jl` are **not** the paper model. Always source `paper/rouse_b2.env` and pass `--k1 $K1 --k2 $K2 --alpha $ALPHA --nu $NU --beta $BETA`, as the `paper/*.sbatch` scripts do.

Optional switches:
- `STOP_FRAC` (default 1) ends every stage once that fraction of the injected linear mass has cyclised. The SI 95% runs use it.
- `DSMC_ADAPTIVE=1` affects only the stage-1 scans in `vis/`.

## Layout

| Path | Content |
|---|---|
| `src/` | The model: `PolymerUtils.jl` (rates), `DSMC.jl` (kinetics), `Network.jl` (ring graph, largest component), `Simulation.jl` (stages), `SweepGelation.jl` (grid sweeps, CLI). Julia 1.10, environment in `Project.toml`/`Manifest.toml`. |
| `vis/` | Stage-1 scans and theory used in the paper: `stage1_*.jl`, `boxsize_convergence.jl`, `rate_env.jl`, `phi_c_theory.py`, `gel_conditions.py`, `b2_optimum.py`, `truncate_cycles.py`; MD rate fit: `md_event_rates.py`, `fit_rates.py`. |
| `paper/` | One SLURM script per paper dataset, the parameter file `rouse_b2.env`, and the generators that write the CSVs read by the plotting code (`generate_mc_*.jl`, `build_mc_stats.py`, `derive_mc_gel_stages.py`). |
| `md_rates/` | MD events and the fitted rates. |
| `archive/` | Earlier rate models (α = 1/2, β = 1.75), other box sizes, pilots and old plotting. These are not used in the paper. |

## Paper datasets

Run from the repository root (`sbatch paper/<script>`). Set `JULIA` if `julia` is not on the `PATH`. The generated CSVs go to `$OUT_DIR`, which defaults to `../paper_figures`, the plotting directory of the companion MD repository.

| Figure | Script | Output |
|---|---|---|
| Fig. 3D–F, SI cyclised valence, SI cyclised-ring sizes | `run_fig3_md_systems.sbatch`, then `python paper/derive_mc_gel_stages.py rouse_b2` in `$OUT_DIR` | `mc_gel_curves_rouse_b2.csv`, `mc_valence_at_stage20_rouse_b2.csv`, `si_data/mc_stage1_ring_sizes_rouse_b2.csv`, `mc_gel_stages_mass_rouse_b2.csv` |
| Fig. 4A (network) | `julia --project=src paper/generate_mc_network_snapshots.jl L MRING NRING MLIN NLIN TRIAL N_STAGES OUT_DIR` with `rouse_b2.env` | `stage*_rings.csv`, `stage*_links.csv` |
| Fig. 4B, SI boundary shape | `run_fig4b_stage1_cycles.sbatch`, `run_fig4b_stage1_phi.sbatch`, then `vis/phi_c_theory.py`, `vis/gel_conditions.py` | `sweep_stage1_cycles200_rouse_b2/`, `sweep_stage1_phi200_rouse_b2/`, `md_rates/*_rouse_b2.csv` |
| Fig. 4C, SI f1 rows | `run_fig4c_map_L800.sbatch` then `python paper/build_mc_stats.py sweep_L800_rouse_b2 $OUT_DIR/mc_rouse_b2/stats_L800.csv`; `run_fig4c_stage1_boundary.sbatch` | `sweep_L800_rouse_b2/`, `sweep_stage1_boundary_rouse_b2/` |
| SI box-size convergence | `run_si_box_convergence.sbatch` | `sweep_convergence_rouse_b2/` |
| SI L = 80 vs L = 800 maps | `run_si_L80L800_small_maps.sbatch`, `run_si_L80L800_L800.sbatch`, `run_si_L80L800_L800_heavy.sbatch`, then `build_mc_stats.py` | `mc_rouse_b2/stats_L80small.csv`, `stats_L800small.csv` |
| SI stage-1 kinetics | `run_si_stagetime.sbatch` (with `rouse_b2.env` for Rouse, the defaults α = ν = 1/2 for the hydrodynamic case) | `sweep_boxsize_convergence/` |
| SI stage duration | `run_si_stage_duration.sbatch` | `sweep_stage1_gel_trace_rows/` |
| SI 95% cyclisation | `run_si_s95_boundary.sbatch`, `run_si_s95_map.sbatch` | `sweep_stage1_phi200_rouse_b2_s95/`, `mc_rouse_b2/stats_L800_s95.csv` |
| SI consolidation | `run_si_consolidation.sbatch` | `sweep_row_plus10_rouse_b2/` |

The detailed map from every figure and number to code and data is in `PAPER_MAP.md`.
