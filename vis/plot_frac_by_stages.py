import os, json, multiprocessing, argparse
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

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
            
            fracs = {1: [], 3: [], 5: [], 10: []}
            
            for t in trials:
                frac_array = t.get('largest_component_fraction', [])
                stages_to_half = t.get('stages_to_half')
                
                # If it didn't gel, we can't calculate 'after gelation'
                if stages_to_half is None:
                    continue
                    
                # stages_to_half is 1-based.
                # Mass fraction AT gelation is at index: stages_to_half - 1
                # 1 stage AFTER gelation is at index: stages_to_half
                # 3 stages AFTER gelation is at index: stages_to_half + 2
                
                for offset in [1, 3, 5, 10]:
                    idx = (stages_to_half - 1) + offset
                    if idx < len(frac_array):
                        fracs[offset].append(frac_array[idx])
                        
            mean_fracs = {
                offset: sum(fracs[offset])/len(fracs[offset]) if fracs[offset] else float('nan')
                for offset in [1, 3, 5, 10]
            }
            return mean_fracs
        except:
            return {1: float('nan'), 3: float('nan'), 5: float('nan'), 10: float('nan')}
    return {1: float('nan'), 3: float('nan'), 5: float('nan'), 10: float('nan')}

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
        
    for stage in [1, 3, 5, 10]:
        df[f'frac_stage_{stage}'] = [r[stage] for r in results]
    
    df = df.dropna(subset=[f'frac_stage_{s}' for s in [1, 3, 5, 10]], how='all')
    if df.empty:
        print("No valid data.")
        return

    plt.style.use('seaborn-v0_8')
    fig, axes = plt.subplots(2, 2, figsize=(14, 10))
    axes = axes.flatten()
    
    stages = [1, 3, 5, 10]
    
    for ax, stage in zip(axes, stages):
        col = f'frac_stage_{stage}'
        # Filter NaNs just for this subplot
        df_sub = df.dropna(subset=[col])
        if df_sub.empty:
            continue
            
        ax.set_facecolor(plt.get_cmap('viridis')(0.0))
        tcf = ax.tricontourf(df_sub["nlin"], df_sub["nring"], df_sub[col], levels=np.linspace(0, 1, 51), cmap='viridis', extend='both')
        ax.set(xlabel=r"$N_{lin}$", ylabel=r"$N_{ring}$", title=f"Mass Fraction {stage} Stages post-Gelation")
        fig.colorbar(tcf, ax=ax, label="Mass Fraction")
        
    plt.tight_layout()
    out_path = os.path.join(args.out_dir, "frac_evolution.png")
    fig.savefig(out_path, dpi=300, bbox_inches='tight')
    plt.close(fig)
    print(f"Saved {out_path}")

if __name__ == '__main__':
    main()
