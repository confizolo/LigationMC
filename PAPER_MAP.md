# Paper map: MC datasets

Every MC result in the paper uses `paper/rouse_b2.env` (k1 = 1, k2 = 0.016449, α = 1, ν = 1/2, β = 2, a = 0.20928). The plotting code is in the companion MD repository (`paper_figures/`, see its `PAPER_MAP.md`).

| Dataset | Script | Raw output (this repository) | CSV read by the plots | Figure |
|---|---|---|---|---|
| 16 MD systems, S = 80σ, 200 runs | `paper/run_fig3_md_systems.sbatch` (`generate_mc_gel_curves.jl`, `generate_mc_valence_at_stage.jl`, `generate_mc_stage1_ring_sizes.jl`), then `derive_mc_gel_stages.py` | – | `mc_gel_curves_rouse_b2.csv`, `mc_gel_stages_mass_rouse_b2.csv`, `mc_valence_at_stage20_rouse_b2.csv`, `si_data/mc_stage1_ring_sizes_rouse_b2.csv` | Fig. 3D–F; SI cyclised valence, cyclised-ring sizes, box size (S = 80) |
| Network snapshot | `paper/generate_mc_network_snapshots.jl` | – | `network_snapshots/rouse_b2_L800_nr20096_nl432_trial1/` | Fig. 4A |
| Stage-1 cycle lengths, S = 800σ | `paper/run_fig4b_stage1_cycles.sbatch` (`vis/stage1_dump_cycles.jl`) | `sweep_stage1_cycles200_rouse_b2/` | read directly | Fig. 4B (P(m)), SI boundary shape |
| Stage-1 scan, 200 runs | `paper/run_fig4b_stage1_phi.sbatch` (`vis/stage1_phi_scan.jl`), then `vis/phi_c_theory.py` | `sweep_stage1_phi200_rouse_b2/`, `md_rates/phi_c_theory_rouse_b2.csv` | read directly | Fig. 4B |
| Single-stage boundary | `paper/run_fig4c_stage1_boundary.sbatch` (`vis/stage1_boundary_scan.jl`) | `sweep_stage1_boundary_rouse_b2/` | read directly | Fig. 4C, SI f1 rows, SI boundary shape |
| Gelation map, S = 800σ, 100 runs | `paper/run_fig4c_map_L800.sbatch` (`src/SweepGelation.jl`), then `build_mc_stats.py` | `sweep_L800_rouse_b2/` | `mc_rouse_b2/stats_L800.csv` | Fig. 4C, SI f1 rows |
| Boundary conditions (Eq. 6, fixed point) | `vis/gel_conditions.py` | `md_rates/gel_conditions_rouse_b2.csv` | read directly | SI boundary shape |
| Box-size convergence | `paper/run_si_box_convergence.sbatch` | `sweep_convergence_rouse_b2/` | read directly | SI box size |
| Maps at S = 80σ and 800σ | `paper/run_si_L80L800_small_maps.sbatch`, `run_si_L80L800_L800*.sbatch`, then `build_mc_stats.py` | `sweep_L80_rouse_b2/`, `sweep_L800small_rouse_b2/` | `mc_rouse_b2/stats_L80small.csv`, `stats_L800small.csv` | SI S = 80 vs 800 |
| Stage-1 duration vs box size | `paper/run_si_stagetime.sbatch` (`vis/boxsize_convergence.jl`), Rouse and hydrodynamic | `sweep_boxsize_convergence/{rouse_b2,A}` | read directly | SI stage-1 kinetics |
| Gel build-up at the boundary minimum | `paper/run_si_stage_duration.sbatch` (`vis/b2_optimum.py`, `vis/stage1_gel_trace_rows.jl`) | `sweep_stage1_gel_trace_rows/rouse_b2_*` | read directly | SI stage duration |
| Stages stopped at 95% cyclised | `paper/run_si_s95_boundary.sbatch` (`vis/truncate_cycles.py`), `paper/run_si_s95_map.sbatch` (`STOP_FRAC=0.95`) | `sweep_stage1_phi200_rouse_b2_s95/`, `sweep_L800_s95_rouse_b2/` | `mc_rouse_b2/stats_L800_s95.csv` | SI 95% |
| Stages after gelation | `paper/run_si_consolidation.sbatch` | `sweep_row_plus10_rouse_b2/` | read directly | SI consolidation |
| Rate fit | `vis/md_event_rates.py` (MD events, `MD_ROOT`), `vis/fit_rates.py` | `md_rates/md_events_stage0.csv`, `md_rates/fit_rates.json` | – | SI rates; k1, k2 of `rouse_b2.env` |

Older-model data still read by the plotting code but not shown in the paper:
- `sweep_stage1_boundary` (α = 1/2): the B_OLD boundary in `plot_figure4_rouse.py`, printed only.
- `mc_rouse/stats_row28032.csv` (β = 1.75): `panel_after`, a side figure not in the SI.
