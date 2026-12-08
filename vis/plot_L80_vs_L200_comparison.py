import argparse
import os
import json
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns

import multiprocessing

import argparse
import os
import json
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
import multiprocessing

# Scaling factor from MD comparison
C_SCALE = 8.3238e+04

def process_row(args):
    row_dict, base_dir = args
    tag = f"L{row_dict['L']}_mring{int(row_dict['mring'])}_nring{int(row_dict['nring'])}_mlin{int(row_dict['mlin'])}_nlin{int(row_dict['nlin'])}"
    
    # Try all possible subdirectories where the data might live
    possible_roots = ["sweepL200_SSA", "sweep_L200", "sweep_L200_2", "sweep_zoom_L200", "sweep_L200", "sweep_L80"]
    jpath = None
    for root in possible_roots:
        test_path = os.path.join(base_dir, root, tag, "results_all.json")
        if os.path.exists(test_path):
            jpath = test_path
            break
            
    if jpath and os.path.exists(jpath):
        try:
            with open(jpath) as f:
                trials = json.load(f).get(tag, [])
                
            m_frac = []
            m_rt = []
            m_tps = []
            for t in trials:
                # stages
                stages = t.get('stages_to_half')
                idx = stages - 1 if stages is not None else min(99, len(t.get('largest_component_fraction', [])) - 1)
                
                # frac
                if 0 <= idx < len(t.get('largest_component_fraction', [])):
                    m_frac.append(t['largest_component_fraction'][idx])
                    
                # real time
                st = t.get('stage_times', [])
                if 0 <= idx < len(st):
                    rt = st[idx] * C_SCALE
                    m_rt.append(rt)
                    m_tps.append(rt / (idx + 1))
                    
            return (
                sum(m_frac)/len(m_frac) if m_frac else float('nan'),
                sum(m_rt)/len(m_rt) if m_rt else float('nan'),
                sum(m_tps)/len(m_tps) if m_tps else float('nan')
            )
        except Exception as e:
            pass
    return float('nan'), float('nan'), float('nan')

def extract_metrics(df, base_dir):
    args_list = [(row.to_dict(), base_dir) for _, row in df.iterrows()]
    with multiprocessing.Pool(processes=8) as pool:
        res = pool.map(process_row, args_list)
    df['mean_frac'] = [r[0] for r in res]
    df['mean_real_time'] = [r[1] for r in res]
    df['mean_time_per_stage'] = [r[2] for r in res]
    return df

def clean_df(df):
    df = df.dropna(subset=["nlin", "nring"])
    df["mean_stages"] = df["mean_stages"].fillna(100.0)
    df = df[df["mean_stages"] > 0]
    return df

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--csv80", required=True)
    parser.add_argument("--csv200", required=True)
    parser.add_argument("--out_dir", required=True)
    args = parser.parse_args()
    
    os.makedirs(args.out_dir, exist_ok=True)
    
    df80 = pd.read_csv(args.csv80)
    df200 = pd.read_csv(args.csv200)
    
    base_dir = "/storage/cmstore02/groups/TAPLab/fconforto-projects/fconforto-olympic-gels-mc/"
    
    df80 = extract_metrics(df80, base_dir)
    df200 = extract_metrics(df200, base_dir)
    
    df80 = clean_df(df80)
    df200 = clean_df(df200)
    
    min_nlin = max(df80["nlin"].min(), df200["nlin"].min())
    max_nlin = min(df80["nlin"].max(), df200["nlin"].max())
    min_nring = max(df80["nring"].min(), df200["nring"].min())
    max_nring = min(df80["nring"].max(), df200["nring"].max())
    
    df80 = df80[(df80["nlin"] >= min_nlin) & (df80["nlin"] <= max_nlin) & (df80["nring"] >= min_nring) & (df80["nring"] <= max_nring)]
    df200 = df200[(df200["nlin"] >= min_nlin) & (df200["nlin"] <= max_nlin) & (df200["nring"] >= min_nring) & (df200["nring"] <= max_nring)]
    
    plt.style.use('seaborn-v0_8')
    
    metrics = [
        ("stages", "viridis", np.linspace(0, 100, 50), [1.0, 2.0, 3.0, 4.0, 5.0, 10, 20, 30, 40, 50]),
        ("frac", "plasma", np.linspace(0, 1.0, 50), np.arange(0.1, 1.05, 0.1)),
        ("real_time", "inferno", None, None),
        ("time_per_stage", "magma", None, None)
    ]
    
    for hue, cmap, level_bins, contour_levels in metrics:
        fig, axes = plt.subplots(1, 2, figsize=(12, 5), sharex=True, sharey=True)
        facecolor = plt.get_cmap(cmap)(1.0 if hue == "stages" else 0.0)
        
        tcf = None
        for ax, df_curr, title in zip(axes, [df80, df200], ["L = 80", "L = 200"]):
            ax.set_facecolor(facecolor)
            if df_curr.empty: continue
            
            # Apply Mlin filter for time plots (REMOVED to prevent holes in L=80)
            plot_df = df_curr.dropna(subset=[f"mean_{hue}"])
            # if "time" in hue:
            #     plot_df = plot_df[plot_df["mlin"] > 1]
            
            if plot_df.empty: continue
            
            v_min = min(df80[f"mean_{hue}"].min(), df200[f"mean_{hue}"].min()) if "time" in hue else level_bins[0]
            v_max = max(df80[f"mean_{hue}"].max(), df200[f"mean_{hue}"].max()) if "time" in hue else level_bins[-1]
            levels = np.linspace(v_min, v_max, 50) if "time" in hue else level_bins
            
            tcf = ax.tricontourf(plot_df["nlin"], plot_df["nring"], plot_df[f"mean_{hue}"], levels=levels, cmap=cmap, extend='both')
            
            if contour_levels is not None:
                CS = ax.tricontour(plot_df["nlin"], plot_df["nring"], plot_df[f"mean_{hue}"], levels=contour_levels, colors='white', linewidths=0.5, alpha=0.8)
                ax.clabel(CS, inline=True, fontsize=8, fmt='%.2f')
                
            ax.set_title(title, fontsize=14, weight='bold')
            ax.set_xlabel(r"$N_{lin}$", fontsize=12)
            if ax == axes[0]:
                ax.set_ylabel(r"$N_{ring}$", fontsize=12)
        
        if tcf:
            cbar = fig.colorbar(tcf, ax=axes.ravel().tolist(), fraction=0.04, pad=0.04)
            cbar.set_label(f"Mean {hue.replace('_', ' ').title()}", size=12)
        
        axes[0].set_xlim(min_nlin, max_nlin)
        axes[0].set_ylim(min_nring, max_nring)
        
        plt.suptitle(f"Phase Diagram Comparison: {hue.replace('_', ' ').title()}", fontsize=16, y=1.05)
        out_path = os.path.join(args.out_dir, f"comparison_{hue}.png")
        fig.savefig(out_path, dpi=300, bbox_inches='tight')
        plt.close(fig)
        print(f"Saved {out_path}")

if __name__ == "__main__":
    main()
