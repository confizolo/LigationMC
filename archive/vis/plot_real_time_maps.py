import os, json, multiprocessing, argparse
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as plt_style

def _process_row(args):
    row_dict, base_dir, possible_roots = args
    tag = f"L{row_dict['L']}_mring{int(row_dict['mring'])}_nring{int(row_dict['nring'])}_mlin{int(row_dict['mlin'])}_nlin{int(row_dict['nlin'])}"
    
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
            
            total_times = []
            times_per_stage = []
            
            for t in trials:
                st = t.get('stage_times', [])
                if not st: continue
                
                if t.get('stages_to_half') is not None:
                    idx = t['stages_to_half'] - 1
                else:
                    idx = min(99, len(st) - 1)
                    
                if 0 <= idx < len(st):
                    real_time = st[idx]
                    total_times.append(real_time)
                    times_per_stage.append(real_time / (idx + 1))
                        
            mean_total = sum(total_times)/len(total_times) if total_times else float('nan')
            mean_per_stage = sum(times_per_stage)/len(times_per_stage) if times_per_stage else float('nan')
            return mean_total, mean_per_stage
        except:
            return float('nan'), float('nan')
    return float('nan'), float('nan')

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--csv200", required=True)
    parser.add_argument("--out_dir", required=True)
    args = parser.parse_args()
    
    os.makedirs(args.out_dir, exist_ok=True)
    
    df = pd.read_csv(args.csv200)
    base_dir = "/storage/cmstore02/groups/TAPLab/fconforto-projects/fconforto-olympic-gels-mc/"
    possible_roots = ["sweep_L200", "sweep_L200_2", "sweep_zoom_L200", "sweep_L200"]
    
    args_list = [(row.to_dict(), base_dir, possible_roots) for _, row in df.iterrows()]
    with multiprocessing.Pool(processes=8) as pool:
        results = pool.map(_process_row, args_list)
        
    C_scale = 8.3238e+04
    df['mean_real_time'] = [r[0] * C_scale for r in results]
    df['mean_time_per_stage'] = [r[1] * C_scale for r in results]
    
    df = df.dropna(subset=['mean_real_time', 'mean_time_per_stage'])
    
    # Filter for Mlin > 20 as requested to avoid zero-time artifact at low Mlin
    df = df[df['mlin'] > 20]
    
    if df.empty:
        print("No valid data.")
        return

    plt.style.use('seaborn-v0_8')
    
    metrics = {
        'mean_real_time': ('Total Real Time to Gelate', 'magma'),
        'mean_time_per_stage': ('Average Real Time per Stage', 'inferno')
    }
    
    for col, (title, cmap) in metrics.items():
        fig, ax = plt.subplots(figsize=(7, 5))
        ax.set_facecolor(plt.get_cmap(cmap)(1.0 if col=='mean_real_time' else 0.0))
        
        # Determine log levels for time as it likely spans orders of magnitude
        min_val = df[col].min()
        max_val = df[col].max()
        if min_val <= 0: min_val = 1e-6
        
        level_bins = np.logspace(np.log10(min_val), np.log10(max_val), 50)
        
        tcf = ax.tricontourf(df["nlin"], df["nring"], df[col], levels=level_bins, cmap=cmap, extend='both')
        
        # Add some contour lines
        contour_levels = np.logspace(np.log10(min_val), np.log10(max_val), 10)
        CS = ax.tricontour(df["nlin"], df["nring"], df[col], levels=contour_levels, colors='white', linewidths=0.5, alpha=0.8)
        
        ax.clabel(CS, inline=True, fontsize=8, fmt='%.1e')
        
        ax.set(xlabel=r"$N_{lin}$", ylabel=r"$N_{ring}$", title=f"L=200 Phase Diagram: {title}")
        import matplotlib.ticker as ticker
        cbar = fig.colorbar(tcf, ax=ax, label=title)
        cbar.ax.yaxis.set_major_locator(ticker.LogLocator())
        cbar.ax.yaxis.set_major_formatter(ticker.LogFormatterSciNotation())
        
        out_path = os.path.join(args.out_dir, f"{col}_map.png")
        fig.savefig(out_path, dpi=300, bbox_inches='tight')
        plt.close(fig)
        print(f"Saved {out_path}")

if __name__ == '__main__':
    main()
