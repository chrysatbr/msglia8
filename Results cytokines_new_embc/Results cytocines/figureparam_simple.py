#!/usr/bin/env python3
"""
===============================================================================
INFLAMMATORY SIGNALING DYNAMICS - TIME-COURSE ANALYSIS
===============================================================================
Comparison: Pathological (tsirka) vs Physiological (ohgomori) microglia

For publication in Nature-style figures.
===============================================================================
"""

import numpy as np
import matplotlib.pyplot as plt
import os

# =============================================================================
# OUTPUT DIRECTORY - ΑΛΛΑΞΕ ΑΥΤΟ ΤΟ PATH
# =============================================================================

OUTPUT_DIR = 'C:/Users/tsimp/msglia1-main/Results cytocines/figures'

# =============================================================================
# NATURE STYLE SETUP
# =============================================================================

def setup_nature_style():
    plt.rcParams.update({
        'font.family': 'sans-serif',
        'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'],
        'font.size': 8,
        'axes.titlesize': 10,
        'axes.labelsize': 9,
        'xtick.labelsize': 8,
        'ytick.labelsize': 8,
        'legend.fontsize': 8,
        'axes.linewidth': 0.5,
        'xtick.major.width': 0.5,
        'ytick.major.width': 0.5,
        'lines.linewidth': 1.2,
        'figure.dpi': 300,
        'savefig.dpi': 300,
        'axes.spines.top': False,
        'axes.spines.right': False,
    })

# Colors - colorblind friendly
COLORS = {
    'pathological': '#E64B35',      # Red
    'physiological': '#4DBBD5',     # Blue
}

# Figure sizes (Nature: single column = 89mm ≈ 3.5in, double = 183mm ≈ 7.2in)
DOUBLE_COL = 7.2

# =============================================================================
# DATA FILES - ΑΛΛΑΞΕ ΤΑ PATHS ΑΝ ΧΡΕΙΑΖΕΤΑΙ
# =============================================================================

DATA_CONFIG = {
    'pathological': [
        # Cell P1: m23_tsirka
        {
            'IL1b': 'C:/Users/tsimp/msglia1-main/Results cytocines/m23_tsirka/2500ms/IL1b_dynamics real time 300.09 s.txt',
            'IL6': 'C:/Users/tsimp/msglia1-main/Results cytocines/m23_tsirka/2500ms/IL6_dynamics real 62.18s.txt',
            'TNFa': 'C:/Users/tsimp/msglia1-main/Results cytocines/m23_tsirka/2500ms/TNFa_dynamics real time 73.14.txt',
        },
        # Cell P2: m30_tsirka
        {
            'IL1b': 'C:/Users/tsimp/msglia1-main/Results cytocines/m30_tsirka/2500ms/IL1b_dynamics_real 136.54s.txt',
            'IL6': 'C:/Users/tsimp/msglia1-main/Results cytocines/m30_tsirka/2500ms/IL6_dynamics real 26.36s.txt',
            'TNFa': 'C:/Users/tsimp/msglia1-main/Results cytocines/m30_tsirka/2500ms/TNFa_dynamics real 34.62s.txt',
        },
        # Cell P3: m32_tsirka
        {
            'IL1b': 'C:/Users/tsimp/msglia1-main/Results cytocines/m32_tsirka/2500ms/IL1b_dynamics 203.84s.txt',
            'IL6': 'C:/Users/tsimp/msglia1-main/Results cytocines/m32_tsirka/2500ms/IL6_dynamics 32.51s.txt',
            'TNFa': 'C:/Users/tsimp/msglia1-main/Results cytocines/m32_tsirka/2500ms/TNFa_dynamics real 45.92s.txt',
        },
    ],
    'physiological': [
        # Cell N1: ohgomori 15
        {
            'IL1b': 'C:/Users/tsimp/msglia1-main/Results cytocines/ohgomori 15/2500ms/IL1b_dynamics 2685.8s.txt',
            'IL6': 'C:/Users/tsimp/msglia1-main/Results cytocines/ohgomori 15/2500ms/IL6_dynamics 448.47s.txt',
            'TNFa': 'C:/Users/tsimp/msglia1-main/Results cytocines/ohgomori 15/2500ms/TNFa_dynamics 290.98s.txt',
        },
        # Cell N2: ohgomori 100.1
        {
            'IL1b': 'C:/Users/tsimp/msglia1-main/Results cytocines/ohgomori 100.1/2500ms/IL1b_dynamics real 3008.4s.txt',
            'IL6': 'C:/Users/tsimp/msglia1-main/Results cytocines/ohgomori 100.1/2500ms/IL6_dynamics 565.93s.txt',
            'TNFa': 'C:/Users/tsimp/msglia1-main/Results cytocines/ohgomori 100.1/2500ms/TNFa_dynamics real 685.33s.txt',
        },
        # Cell N3: ohgomori 100.6
        {
            'IL1b': 'C:/Users/tsimp/msglia1-main/Results cytocines/ohgomori 100.6/2500ms/IL1b_dynamics 2780.5s.txt',
            'IL6': 'C:/Users/tsimp/msglia1-main/Results cytocines/ohgomori 100.6/2500ms/IL6_dynamics 933.6s.txt',
            'TNFa': 'C:/Users/tsimp/msglia1-main/Results cytocines/ohgomori 100.6/2500ms/TNFa_dynamics 520.38s.txt',
        },
    ],
}

# =============================================================================
# PARAMETERS MAPPING
# =============================================================================

# Column indices for each file type
# IL1b: 0=Time, 1=LPS, 2=Pro-IL1b, 3=IL1b, 4=Inflammasome, 5=IL10, 6=TGFb, 7=TNFa
# IL6:  0=Time, 1=LPS, 2=IL6, 3=IL10, 4=STAT3
# TNFa: 0=Time, 1=LPS, 2=TNFa, 3=IL10, 4=TGFb, 5=NFkB

MAIN_PARAMETERS = {
    'IL-1β': ('IL1b', 3),
    'IL-6': ('IL6', 2),
    'TNF-α': ('TNFa', 2),
    'IL-10': ('IL1b', 5),
    'TGF-β': ('IL1b', 6),
    'NF-κB': ('TNFa', 5),
    'STAT3': ('IL6', 4),
    'Inflammasome': ('IL1b', 4),
}

# =============================================================================
# DATA LOADING
# =============================================================================

def load_all_data(config):
    """Load all data files."""
    all_data = {}
    
    for group in ['pathological', 'physiological']:
        all_data[group] = []
        
        for cell_idx, cell_files in enumerate(config[group]):
            cell_data = {}
            
            for file_type, filepath in cell_files.items():
                if os.path.exists(filepath):
                    try:
                        data = np.loadtxt(filepath)
                        cell_data[file_type] = data
                        print(f"  ✓ {group} cell {cell_idx+1}: {file_type}")
                    except Exception as e:
                        print(f"  ⚠ Error loading {filepath}: {e}")
                else:
                    print(f"  ⚠ File not found: {filepath}")
            
            if cell_data:
                all_data[group].append(cell_data)
    
    return all_data

# =============================================================================
# PLOTTING FUNCTIONS
# =============================================================================

def interpolate_to_common_time(time_arrays, value_arrays):
    """Interpolate multiple time series to a common time axis."""
    if not time_arrays or not value_arrays:
        return None, None
    
    min_time = max(t[0] for t in time_arrays)
    max_time = min(t[-1] for t in time_arrays)
    common_time = np.linspace(min_time, max_time, 1000)
    
    interpolated = []
    for time, values in zip(time_arrays, value_arrays):
        interp_values = np.interp(common_time, time, values)
        interpolated.append(interp_values)
    
    return common_time, np.array(interpolated)

def compute_mean_sem(values_2d):
    """Compute mean and SEM across rows."""
    mean = np.mean(values_2d, axis=0)
    sem = np.std(values_2d, axis=0) / np.sqrt(values_2d.shape[0])
    return mean, sem

def plot_parameter(ax, all_data, param_name, file_type, col_idx, show_legend=True):
    """Plot a single parameter comparing pathological vs physiological."""
    
    for group, color, label in [
        ('pathological', COLORS['pathological'], 'Pathological'),
        ('physiological', COLORS['physiological'], 'Physiological'),
    ]:
        if group not in all_data or not all_data[group]:
            continue
        
        time_arrays = []
        value_arrays = []
        
        for cell_data in all_data[group]:
            if file_type in cell_data:
                data = cell_data[file_type]
                if col_idx < data.shape[1]:
                    time_arrays.append(data[:, 0])
                    value_arrays.append(data[:, col_idx])
        
        if not time_arrays:
            continue
        
        # Interpolate to common time
        common_time, interpolated = interpolate_to_common_time(time_arrays, value_arrays)
        
        if common_time is None:
            continue
        
        # Convert to seconds
        common_time = common_time / 1000
        
        # Compute mean ± SEM
        if interpolated.shape[0] > 1:
            mean, sem = compute_mean_sem(interpolated)
            ax.plot(common_time, mean, color=color, linewidth=1.2, label=label)
            ax.fill_between(common_time, mean - sem, mean + sem, 
                          color=color, alpha=0.2, linewidth=0)
        else:
            ax.plot(common_time, interpolated[0], color=color, linewidth=1.2, label=label)
    
    ax.set_xlabel('Time (s)')
    ax.set_ylabel('Concentration')
    ax.set_title(param_name, fontweight='bold', fontsize=10)
    ax.ticklabel_format(style='scientific', axis='y', scilimits=(0,0))
    
    if show_legend:
        ax.legend(frameon=False, loc='best')

# =============================================================================
# MAIN ANALYSIS
# =============================================================================

def run_analysis():
    """Run the complete analysis."""
    
    print("\n" + "=" * 60)
    print("INFLAMMATORY SIGNALING DYNAMICS ANALYSIS")
    print("Pathological vs Physiological Microglia")
    print("=" * 60)
    
    # Create output directory
    os.makedirs(OUTPUT_DIR, exist_ok=True)
    print(f"\nOutput directory: {OUTPUT_DIR}")
    
    # Load data
    print("\n[1/4] Loading data...")
    print("-" * 40)
    all_data = load_all_data(DATA_CONFIG)
    
    n_path = len(all_data.get('pathological', []))
    n_phys = len(all_data.get('physiological', []))
    print(f"\nLoaded: {n_path} pathological, {n_phys} physiological cells")
    
    if n_path == 0 and n_phys == 0:
        print("\n⚠ No data loaded! Check file paths in DATA_CONFIG.")
        return
    
    setup_nature_style()
    
    # ==========================================================================
    # FIGURE 1: ALL PARAMETERS (2x4 grid)
    # ==========================================================================
    print("\n[2/4] Creating main figure (all parameters)...")
    
    fig, axes = plt.subplots(2, 4, figsize=(DOUBLE_COL, 4.5))
    params = list(MAIN_PARAMETERS.keys())
    
    for idx, param in enumerate(params):
        row = idx // 4
        col = idx % 4
        ax = axes[row, col]
        file_type, col_idx = MAIN_PARAMETERS[param]
        plot_parameter(ax, all_data, param, file_type, col_idx, show_legend=(idx == 0))
    
    plt.tight_layout()
    filepath = os.path.join(OUTPUT_DIR, 'Figure1_AllParameters.pdf')
    fig.savefig(filepath, format='pdf')
    fig.savefig(filepath.replace('.pdf', '.png'), dpi=300)
    plt.close()
    print(f"  ✓ {filepath}")
    
    # ==========================================================================
    # FIGURE 2: CYTOKINES ONLY (IL-1β, IL-6, TNF-α)
    # ==========================================================================
    print("\n[3/4] Creating cytokines figure...")
    
    fig, axes = plt.subplots(1, 3, figsize=(DOUBLE_COL, 2.5))
    cytokines = [('IL-1β', 'IL1b', 3), ('IL-6', 'IL6', 2), ('TNF-α', 'TNFa', 2)]
    
    for idx, (name, file_type, col_idx) in enumerate(cytokines):
        plot_parameter(axes[idx], all_data, name, file_type, col_idx, show_legend=(idx == 0))
    
    plt.tight_layout()
    filepath = os.path.join(OUTPUT_DIR, 'Figure2_Cytokines.pdf')
    fig.savefig(filepath, format='pdf')
    fig.savefig(filepath.replace('.pdf', '.png'), dpi=300)
    plt.close()
    print(f"  ✓ {filepath}")
    
    # ==========================================================================
    # FIGURE 3: SIGNALING (NF-κB, STAT3, Inflammasome)
    # ==========================================================================
    print("\n[4/4] Creating signaling figure...")
    
    fig, axes = plt.subplots(1, 3, figsize=(DOUBLE_COL, 2.5))
    signaling = [('NF-κB', 'TNFa', 5), ('STAT3', 'IL6', 4), ('Inflammasome', 'IL1b', 4)]
    
    for idx, (name, file_type, col_idx) in enumerate(signaling):
        plot_parameter(axes[idx], all_data, name, file_type, col_idx, show_legend=(idx == 0))
    
    plt.tight_layout()
    filepath = os.path.join(OUTPUT_DIR, 'Figure3_Signaling.pdf')
    fig.savefig(filepath, format='pdf')
    fig.savefig(filepath.replace('.pdf', '.png'), dpi=300)
    plt.close()
    print(f"  ✓ {filepath}")
    
    # ==========================================================================
    # SUMMARY STATISTICS
    # ==========================================================================
    print("\n" + "=" * 60)
    print("PEAK VALUES COMPARISON")
    print("=" * 60)
    print(f"{'Parameter':<15} {'Pathological':>15} {'Physiological':>15} {'Ratio':>10}")
    print("-" * 60)
    
    for param, (file_type, col_idx) in MAIN_PARAMETERS.items():
        # Get max values for each group
        path_maxes = []
        phys_maxes = []
        
        for cell_data in all_data.get('pathological', []):
            if file_type in cell_data:
                path_maxes.append(np.max(cell_data[file_type][:, col_idx]))
        
        for cell_data in all_data.get('physiological', []):
            if file_type in cell_data:
                phys_maxes.append(np.max(cell_data[file_type][:, col_idx]))
        
        if path_maxes and phys_maxes:
            p_mean = np.mean(path_maxes)
            n_mean = np.mean(phys_maxes)
            ratio = p_mean / n_mean if n_mean > 0 else float('inf')
            print(f"{param:<15} {p_mean:>15.4e} {n_mean:>15.4e} {ratio:>10.2f}x")
    
    print("=" * 60)
    print(f"\nAll figures saved to: {OUTPUT_DIR}")
    print("=" * 60)

# =============================================================================
# RUN
# =============================================================================

if __name__ == "__main__":
    run_analysis()