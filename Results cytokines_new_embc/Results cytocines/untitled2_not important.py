#!/usr/bin/env python3
"""
===============================================================================
GEOMETRY - CYTOKINE CORRELATION ANALYSIS (Fixed for multi-block files)
===============================================================================
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy import stats
from scipy.stats import pearsonr, spearmanr
import os

# =============================================================================
# OUTPUT DIRECTORY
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
        'lines.linewidth': 1.2,
        'figure.dpi': 300,
        'savefig.dpi': 300,
        'axes.spines.top': False,
        'axes.spines.right': False,
    })

COLORS = {
    'pathological': '#E64B35',
    'physiological': '#4DBBD5',
}

# =============================================================================
# DATA PATHS
# =============================================================================

GEOMETRY_FILES = {
    'm23_tsirka': 'C:/Users/tsimp/msglia1-main/Results cytocines/m23_tsirka/VolumFraction.txt',
    'm30_tsirka': 'C:/Users/tsimp/msglia1-main/Results cytocines/m30_tsirka/VolumFraction.txt',
    'm32_tsirka': 'C:/Users/tsimp/msglia1-main/Results cytocines/m32_tsirka/VolumFraction.txt',
    'ohgomori_15': 'C:/Users/tsimp/msglia1-main/Results cytocines/ohgomori 15/VolumFraction.txt',
    'ohgomori_100_1': 'C:/Users/tsimp/msglia1-main/Results cytocines/ohgomori 100.1/VolumFraction.txt',
    'ohgomori_100_6': 'C:/Users/tsimp/msglia1-main/Results cytocines/ohgomori 100.6/VolumFraction.txt',
}

CYTOKINE_FILES = {
    'm23_tsirka': {
        'IL1b': 'C:/Users/tsimp/msglia1-main/Results cytocines/m23_tsirka/2500ms/IL1b_dynamics real time 300.09 s.txt',
        'IL6': 'C:/Users/tsimp/msglia1-main/Results cytocines/m23_tsirka/2500ms/IL6_dynamics real 62.18s.txt',
        'TNFa': 'C:/Users/tsimp/msglia1-main/Results cytocines/m23_tsirka/2500ms/TNFa_dynamics real time 73.14.txt',
    },
    'm30_tsirka': {
        'IL1b': 'C:/Users/tsimp/msglia1-main/Results cytocines/m30_tsirka/2500ms/IL1b_dynamics_real 136.54s.txt',
        'IL6': 'C:/Users/tsimp/msglia1-main/Results cytocines/m30_tsirka/2500ms/IL6_dynamics real 26.36s.txt',
        'TNFa': 'C:/Users/tsimp/msglia1-main/Results cytocines/m30_tsirka/2500ms/TNFa_dynamics real 34.62s.txt',
    },
    'm32_tsirka': {
        'IL1b': 'C:/Users/tsimp/msglia1-main/Results cytocines/m32_tsirka/2500ms/IL1b_dynamics 203.84s.txt',
        'IL6': 'C:/Users/tsimp/msglia1-main/Results cytocines/m32_tsirka/2500ms/IL6_dynamics 32.51s.txt',
        'TNFa': 'C:/Users/tsimp/msglia1-main/Results cytocines/m32_tsirka/2500ms/TNFa_dynamics real 45.92s.txt',
    },
    'ohgomori_15': {
        'IL1b': 'C:/Users/tsimp/msglia1-main/Results cytocines/ohgomori 15/2500ms/IL1b_dynamics 2685.8s.txt',
        'IL6': 'C:/Users/tsimp/msglia1-main/Results cytocines/ohgomori 15/2500ms/IL6_dynamics 448.47s.txt',
        'TNFa': 'C:/Users/tsimp/msglia1-main/Results cytocines/ohgomori 15/2500ms/TNFa_dynamics 290.98s.txt',
    },
    'ohgomori_100_1': {
        'IL1b': 'C:/Users/tsimp/msglia1-main/Results cytocines/ohgomori 100.1/2500ms/IL1b_dynamics real 3008.4s.txt',
        'IL6': 'C:/Users/tsimp/msglia1-main/Results cytocines/ohgomori 100.1/2500ms/IL6_dynamics 565.93s.txt',
        'TNFa': 'C:/Users/tsimp/msglia1-main/Results cytocines/ohgomori 100.1/2500ms/TNFa_dynamics real 685.33s.txt',
    },
    'ohgomori_100_6': {
        'IL1b': 'C:/Users/tsimp/msglia1-main/Results cytocines/ohgomori 100.6/2500ms/IL1b_dynamics 2780.5s.txt',
        'IL6': 'C:/Users/tsimp/msglia1-main/Results cytocines/ohgomori 100.6/2500ms/IL6_dynamics 933.6s.txt',
        'TNFa': 'C:/Users/tsimp/msglia1-main/Results cytocines/ohgomori 100.6/2500ms/TNFa_dynamics 520.38s.txt',
    },
}

CELL_GROUPS = {
    'm23_tsirka': 'pathological',
    'm30_tsirka': 'pathological',
    'm32_tsirka': 'pathological',
    'ohgomori_15': 'physiological',
    'ohgomori_100_1': 'physiological',
    'ohgomori_100_6': 'physiological',
}

# =============================================================================
# DATA LOADING - FIXED FOR MULTI-BLOCK FILES
# =============================================================================

def load_geometry_file(filepath):
    """
    Load VolumFraction.txt file that may have multiple header blocks.
    Skips any line starting with 'L' (header lines).
    """
    try:
        data_rows = []
        
        with open(filepath, 'r') as f:
            for line in f:
                line = line.strip()
                if not line:
                    continue
                
                # Skip header lines (start with 'L')
                if line.startswith('L'):
                    continue
                
                # Try to parse as numbers
                try:
                    parts = line.split()
                    values = [float(p) for p in parts]
                    if len(values) >= 5:
                        data_rows.append(values[:5])
                except ValueError:
                    continue
        
        if not data_rows:
            print(f"    No valid data rows found")
            return None
        
        data = np.array(data_rows)
        
        # Columns: L (distance), V_Ratio, Volume, Surface, Surface/Volume
        distance = data[:, 0]
        v_ratio = data[:, 1]
        volume = data[:, 2]
        surface = data[:, 3]
        sv_ratio = data[:, 4]
        
        return {
            'total_volume': np.sum(volume),
            'total_surface': np.sum(surface),
            'max_sv_ratio': np.max(sv_ratio),
            'mean_sv_ratio': np.mean(sv_ratio),
            'max_distance': np.max(distance),
            'n_compartments': len(data_rows),
        }
    except Exception as e:
        print(f"  ⚠ Error loading {filepath}: {e}")
        return None

def load_cytokine_peaks(cell_files):
    """Load cytokine files and extract peak values."""
    peaks = {}
    col_indices = {'IL1b': 3, 'IL6': 2, 'TNFa': 2}
    
    for cytokine, filepath in cell_files.items():
        if os.path.exists(filepath):
            try:
                data = np.loadtxt(filepath)
                col = col_indices.get(cytokine, 2)
                peaks[f'{cytokine}_peak'] = np.max(data[:, col])
                
                # Get STAT3 from IL6 file
                if cytokine == 'IL6' and data.shape[1] > 4:
                    peaks['STAT3_peak'] = np.max(data[:, 4])
                # Get NFkB from TNFa file
                if cytokine == 'TNFa' and data.shape[1] > 5:
                    peaks['NFkB_peak'] = np.max(data[:, 5])
            except Exception as e:
                print(f"  ⚠ Error: {e}")
    
    return peaks

def load_all_data():
    """Load all data."""
    all_data = []
    
    print("\nLoading data...")
    print("-" * 50)
    
    for cell_id in CELL_GROUPS.keys():
        cell_data = {'cell_id': cell_id, 'group': CELL_GROUPS[cell_id]}
        
        # Load geometry
        if cell_id in GEOMETRY_FILES and os.path.exists(GEOMETRY_FILES[cell_id]):
            geom = load_geometry_file(GEOMETRY_FILES[cell_id])
            if geom:
                cell_data.update(geom)
                print(f"  ✓ {cell_id}: geometry ({geom['n_compartments']} compartments)")
        else:
            print(f"  ⚠ {cell_id}: geometry not found")
        
        # Load cytokines
        if cell_id in CYTOKINE_FILES:
            peaks = load_cytokine_peaks(CYTOKINE_FILES[cell_id])
            cell_data.update(peaks)
            if peaks:
                print(f"  ✓ {cell_id}: cytokines")
        
        all_data.append(cell_data)
    
    return pd.DataFrame(all_data)

# =============================================================================
# PLOTTING
# =============================================================================

def plot_geometry_comparison(df, output_dir):
    """Compare geometry between groups."""
    setup_nature_style()
    
    geom_vars = ['total_volume', 'total_surface', 'max_sv_ratio', 'max_distance']
    geom_labels = ['Total Volume (μm³)', 'Total Surface (μm²)', 'Max S/V Ratio', 'Max Distance (μm)']
    
    fig, axes = plt.subplots(1, 4, figsize=(7.2, 2.2))
    
    for idx, (var, label) in enumerate(zip(geom_vars, geom_labels)):
        ax = axes[idx]
        
        if var not in df.columns:
            ax.set_visible(False)
            continue
        
        path_data = df[df['group'] == 'pathological'][var].dropna()
        phys_data = df[df['group'] == 'physiological'][var].dropna()
        
        x = [0, 1]
        means = [path_data.mean() if len(path_data) > 0 else 0, 
                phys_data.mean() if len(phys_data) > 0 else 0]
        sems = [path_data.std()/np.sqrt(len(path_data)) if len(path_data) > 1 else 0,
                phys_data.std()/np.sqrt(len(phys_data)) if len(phys_data) > 1 else 0]
        
        ax.bar(x, means, yerr=sems, capsize=3,
              color=[COLORS['pathological'], COLORS['physiological']],
              alpha=0.7, edgecolor='black', linewidth=0.5)
        
        # Individual points with jitter
        jitter = 0.08
        ax.scatter(np.random.uniform(-jitter, jitter, len(path_data)), 
                  path_data, color='black', s=25, zorder=5)
        ax.scatter(1 + np.random.uniform(-jitter, jitter, len(phys_data)), 
                  phys_data, color='black', s=25, zorder=5)
        
        ax.set_xticks(x)
        ax.set_xticklabels(['Path', 'Phys'])
        ax.set_ylabel(label)
        
        # Stats
        if len(path_data) >= 2 and len(phys_data) >= 2:
            _, p = stats.mannwhitneyu(path_data, phys_data)
            sig = '***' if p < 0.001 else '**' if p < 0.01 else '*' if p < 0.05 else 'ns'
            y_max = max(max(path_data), max(phys_data)) * 1.15
            ax.text(0.5, y_max, sig, ha='center', fontsize=9)
    
    plt.tight_layout()
    fig.savefig(os.path.join(output_dir, 'Figure_Geometry_Comparison.pdf'))
    fig.savefig(os.path.join(output_dir, 'Figure_Geometry_Comparison.png'), dpi=300)
    plt.close()

def plot_correlation_scatter(df, output_dir):
    """Scatter plots of geometry vs cytokines."""
    setup_nature_style()
    
    plots = [
        ('total_surface', 'IL1b_peak', 'Total Surface (μm²)', 'IL-1β Peak'),
        ('total_surface', 'IL6_peak', 'Total Surface (μm²)', 'IL-6 Peak'),
        ('max_sv_ratio', 'IL1b_peak', 'Max S/V Ratio', 'IL-1β Peak'),
        ('max_sv_ratio', 'TNFa_peak', 'Max S/V Ratio', 'TNF-α Peak'),
    ]
    
    fig, axes = plt.subplots(2, 2, figsize=(5.5, 5))
    axes = axes.flatten()
    
    for idx, (x_var, y_var, x_label, y_label) in enumerate(plots):
        ax = axes[idx]
        
        if x_var not in df.columns or y_var not in df.columns:
            ax.set_visible(False)
            continue
        
        for group, color, marker in [
            ('pathological', COLORS['pathological'], 'o'),
            ('physiological', COLORS['physiological'], 's')
        ]:
            gdf = df[df['group'] == group]
            valid = gdf[[x_var, y_var]].dropna()
            if len(valid) > 0:
                ax.scatter(valid[x_var], valid[y_var], c=color, marker=marker, s=80,
                          alpha=0.8, edgecolors='black', linewidths=0.5,
                          label=group.capitalize())
        
        # Regression (all data)
        valid = df[[x_var, y_var]].dropna()
        if len(valid) >= 3:
            slope, intercept, r, p, _ = stats.linregress(valid[x_var], valid[y_var])
            x_line = np.linspace(valid[x_var].min(), valid[x_var].max(), 100)
            ax.plot(x_line, slope * x_line + intercept, 'k--', linewidth=0.8, alpha=0.5)
            ax.text(0.05, 0.95, f'r = {r:.2f}\np = {p:.3f}', 
                   transform=ax.transAxes, fontsize=7, verticalalignment='top')
        
        ax.set_xlabel(x_label)
        ax.set_ylabel(y_label)
        ax.ticklabel_format(style='scientific', axis='y', scilimits=(0,0))
        
        if idx == 0:
            ax.legend(frameon=False, fontsize=7)
    
    plt.tight_layout()
    fig.savefig(os.path.join(output_dir, 'Figure_Geometry_Cytokine_Scatter.pdf'))
    fig.savefig(os.path.join(output_dir, 'Figure_Geometry_Cytokine_Scatter.png'), dpi=300)
    plt.close()

def plot_correlation_heatmap(df, output_dir):
    """Correlation heatmap."""
    setup_nature_style()
    
    geom_cols = ['total_volume', 'total_surface', 'max_sv_ratio', 'max_distance']
    cyto_cols = ['IL1b_peak', 'IL6_peak', 'TNFa_peak', 'STAT3_peak', 'NFkB_peak']
    
    geom_cols = [c for c in geom_cols if c in df.columns]
    cyto_cols = [c for c in cyto_cols if c in df.columns]
    all_cols = geom_cols + cyto_cols
    
    if len(all_cols) < 2:
        return
    
    corr_matrix = df[all_cols].corr()
    
    fig, ax = plt.subplots(figsize=(6, 5))
    
    im = ax.imshow(corr_matrix.values, cmap='RdBu_r', vmin=-1, vmax=1, aspect='auto')
    
    labels = {
        'total_volume': 'Volume', 'total_surface': 'Surface',
        'max_sv_ratio': 'S/V Ratio', 'max_distance': 'Max Dist',
        'IL1b_peak': 'IL-1β', 'IL6_peak': 'IL-6', 'TNFa_peak': 'TNF-α',
        'STAT3_peak': 'STAT3', 'NFkB_peak': 'NF-κB',
    }
    display_labels = [labels.get(c, c) for c in all_cols]
    
    ax.set_xticks(range(len(all_cols)))
    ax.set_yticks(range(len(all_cols)))
    ax.set_xticklabels(display_labels, rotation=45, ha='right')
    ax.set_yticklabels(display_labels)
    
    # Add correlation values
    for i in range(len(all_cols)):
        for j in range(len(all_cols)):
            val = corr_matrix.values[i, j]
            color = 'white' if abs(val) > 0.5 else 'black'
            ax.text(j, i, f'{val:.2f}', ha='center', va='center', color=color, fontsize=7)
    
    plt.colorbar(im, label='Correlation')
    ax.set_title('Geometry-Cytokine Correlations', fontweight='bold')
    
    plt.tight_layout()
    fig.savefig(os.path.join(output_dir, 'Figure_Correlation_Heatmap.pdf'))
    fig.savefig(os.path.join(output_dir, 'Figure_Correlation_Heatmap.png'), dpi=300)
    plt.close()

# =============================================================================
# MAIN
# =============================================================================

def run_analysis():
    print("\n" + "=" * 60)
    print("GEOMETRY - CYTOKINE CORRELATION ANALYSIS")
    print("=" * 60)
    
    os.makedirs(OUTPUT_DIR, exist_ok=True)
    
    df = load_all_data()
    
    n_path = len(df[df['group'] == 'pathological'])
    n_phys = len(df[df['group'] == 'physiological'])
    
    # Count cells with complete geometry data
    n_path_geom = len(df[(df['group'] == 'pathological') & df['total_volume'].notna()])
    n_phys_geom = len(df[(df['group'] == 'physiological') & df['total_volume'].notna()])
    
    print(f"\nLoaded {len(df)} cells")
    print(f"  Pathological: {n_path} ({n_path_geom} with geometry)")
    print(f"  Physiological: {n_phys} ({n_phys_geom} with geometry)")
    
    # Print data
    print("\n" + "-" * 60)
    print("DATA SUMMARY")
    print("-" * 60)
    pd.set_option('display.max_columns', None)
    pd.set_option('display.width', None)
    print(df.to_string())
    
    # Save CSV
    df.to_csv(os.path.join(OUTPUT_DIR, 'geometry_cytokine_data.csv'), index=False)
    
    # Create figures
    print("\n" + "-" * 60)
    print("CREATING FIGURES")
    print("-" * 60)
    
    plot_geometry_comparison(df, OUTPUT_DIR)
    print("  ✓ Figure_Geometry_Comparison.pdf")
    
    plot_correlation_scatter(df, OUTPUT_DIR)
    print("  ✓ Figure_Geometry_Cytokine_Scatter.pdf")
    
    plot_correlation_heatmap(df, OUTPUT_DIR)
    print("  ✓ Figure_Correlation_Heatmap.pdf")
    
    # Print correlations
    print("\n" + "-" * 60)
    print("KEY CORRELATIONS")
    print("-" * 60)
    
    pairs = [
        ('total_surface', 'IL1b_peak'),
        ('total_surface', 'IL6_peak'),
        ('max_sv_ratio', 'IL1b_peak'),
        ('max_sv_ratio', 'TNFa_peak'),
        ('total_volume', 'IL1b_peak'),
    ]
    
    for x, y in pairs:
        if x in df.columns and y in df.columns:
            valid = df[[x, y]].dropna()
            if len(valid) >= 3:
                r, p = pearsonr(valid[x], valid[y])
                sig = '***' if p < 0.001 else '**' if p < 0.01 else '*' if p < 0.05 else ''
                print(f"  {x} vs {y}: r = {r:.3f}, p = {p:.4f} {sig}")
    
    print("\n" + "=" * 60)
    print(f"All figures saved to: {OUTPUT_DIR}")
    print("=" * 60)

if __name__ == "__main__":
    run_analysis()