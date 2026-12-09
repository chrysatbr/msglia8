# -*- coding: utf-8 -*-
"""
Created on Wed Jan  7 17:00:41 2026

@author: tsimp
"""

#!/usr/bin/env python3
"""
TRPA1 Microglia Simulation Analysis
=====================================
One plot per variable with all cell models overlaid.

Columns (from file header):
1. time (ms)        - Time
2. OxStress         - Oxidative Stress
3. [Ca2+]i (mM)     - Intracellular Calcium concentration
4. OpenProb         - Open Probability (Po)
5. NFkB             - NF-κB activation
6. TNFa             - TNF-α cytokine
7. IL1b             - IL-1β cytokine
8. iCa (mA/cm²)     - Calcium current
9. iNa              - Sodium current
10. iK              - Potassium current
11. iTRPA1          - TRPA1 channel current
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path

# =============================================================================
# CONFIGURATION
# =============================================================================

BASE_PATH = Path("C:/Users/tsimp/msglia1-main/Results_mech/trpa1")

DATASETS = {
    "m23_tsirka": "m23_tsirka/2500ms (real time 0.7s)/TRPA1_microglia_dynamics.txt",
    "m30_tsirka": "m30_tsirka/2500ms (real time 0.42s)/TRPA1_microglia_dynamics.txt",
    "m32_tsirka": "m32_tsirka/2500ms (real time 0.5s)/TRPA1_microglia_dynamics.txt",
    "ohgomori_100.1": "ohgomori 100.1/2500ms (real time 10s)/TRPA1_microglia_dynamics.txt",
    "ohgomori_100.6": "ohgomori 100.6/2500ms (real time 6s)/TRPA1_microglia_dynamics.txt",
    "ohgomori_15": "ohgomori 15/2500ms (real time 3s)/TRPA1_microglia_dynamics.txt",
}

# Column names matching the file header
COLUMNS = ['t', 'OxStress', 'Ca_i', 'Po', 'NFkB', 'TNFa', 'IL1b', 'ica', 'ina', 'ik', 'itrpa1']

# Colors for each cell model
COLORS = {
    "m23_tsirka": "#1f77b4",
    "m30_tsirka": "#ff7f0e",
    "m32_tsirka": "#2ca02c",
    "ohgomori_100.1": "#d62728",
    "ohgomori_100.6": "#9467bd",
    "ohgomori_15": "#8c564b",
}

# Line styles for variety
LINESTYLES = {
    "m23_tsirka": "-",
    "m30_tsirka": "-",
    "m32_tsirka": "-",
    "ohgomori_100.1": "--",
    "ohgomori_100.6": "--",
    "ohgomori_15": "--",
}

# =============================================================================
# DATA LOADING
# =============================================================================

def load_dataset(filepath):
    """Load a single TRPA1 dataset (has header lines starting with #)."""
    try:
        # Read file, skip comment lines starting with #
        df = pd.read_csv(filepath, sep=r'\s+', comment='#', header=None, names=COLUMNS)
        df = df.apply(pd.to_numeric, errors='coerce')
        return df
    except Exception as e:
        print(f"Error loading {filepath}: {e}")
        return None

def load_all_datasets(base_path, datasets_dict):
    """Load all datasets."""
    data = {}
    for name, rel_path in datasets_dict.items():
        filepath = base_path / rel_path
        if filepath.exists():
            df = load_dataset(filepath)
            if df is not None:
                data[name] = df
                print(f"✓ Loaded {name}: {len(df)} points")
        else:
            print(f"✗ Not found: {filepath}")
    return data

# =============================================================================
# PLOTTING - One plot per variable
# =============================================================================

def create_single_variable_plot(data, column, ylabel, title, filename, output_dir):
    """Create a single plot for one variable with all cells."""
    fig, ax = plt.subplots(figsize=(14, 8))
    
    for name, df in data.items():
        ax.plot(df['t'], df[column], 
                label=name, 
                color=COLORS.get(name, 'gray'),
                linestyle=LINESTYLES.get(name, '-'),
                linewidth=1.8)
    
    ax.set_xlabel('Time (ms)', fontsize=14)
    ax.set_ylabel(ylabel, fontsize=14)
    ax.set_title(title, fontsize=16, fontweight='bold')
    ax.legend(loc='best', fontsize=11, framealpha=0.9)
    ax.grid(True, alpha=0.3)
    ax.tick_params(axis='both', labelsize=12)
    
    # Add minor gridlines
    ax.minorticks_on()
    ax.grid(True, which='minor', alpha=0.1)
    
    plt.tight_layout()
    save_path = output_dir / filename
    plt.savefig(save_path, dpi=150, bbox_inches='tight')
    plt.close()
    print(f"  ✓ Saved: {filename}")
    return save_path

def create_all_plots(data, output_dir):
    """Generate all individual variable plots."""
    
    # Define all variables to plot
    variables = [
        ('itrpa1', 'iTRPA1 (mA/cm²)', 'TRPA1: Channel Current - All Cells', 'trpa1_itrpa1.png'),
        ('ica', 'iCa (mA/cm²)', 'TRPA1: Calcium Current - All Cells', 'trpa1_ica.png'),
        ('ina', 'iNa (mA/cm²)', 'TRPA1: Sodium Current - All Cells', 'trpa1_ina.png'),
        ('ik', 'iK (mA/cm²)', 'TRPA1: Potassium Current - All Cells', 'trpa1_ik.png'),
        ('Po', 'Open Probability', 'TRPA1: Open Probability - All Cells', 'trpa1_Po.png'),
        ('Ca_i', '[Ca²⁺]ᵢ (mM)', 'TRPA1: Intracellular Calcium - All Cells', 'trpa1_calcium.png'),
        ('OxStress', 'Oxidative Stress', 'TRPA1: Oxidative Stress - All Cells', 'trpa1_oxstress.png'),
        ('NFkB', 'NF-κB Activation', 'TRPA1: NF-κB Signaling - All Cells', 'trpa1_nfkb.png'),
        ('TNFa', 'TNF-α', 'TRPA1: TNF-α Expression - All Cells', 'trpa1_tnfa.png'),
        ('IL1b', 'IL-1β', 'TRPA1: IL-1β Expression - All Cells', 'trpa1_il1b.png'),
    ]
    
    saved_files = []
    for col, ylabel, title, filename in variables:
        path = create_single_variable_plot(data, col, ylabel, title, filename, output_dir)
        saved_files.append(path)
    
    return saved_files

def create_combined_currents_plot(data, output_dir):
    """Create a 2x2 subplot with all ionic currents for comparison."""
    fig, axes = plt.subplots(2, 2, figsize=(16, 12))
    
    currents = [
        ('itrpa1', 'iTRPA1 (mA/cm²)', 'TRPA1 Current', axes[0, 0]),
        ('ica', 'iCa (mA/cm²)', 'Calcium Current', axes[0, 1]),
        ('ina', 'iNa (mA/cm²)', 'Sodium Current', axes[1, 0]),
        ('ik', 'iK (mA/cm²)', 'Potassium Current', axes[1, 1]),
    ]
    
    for col, ylabel, title, ax in currents:
        for name, df in data.items():
            ax.plot(df['t'], df[col], 
                    label=name, 
                    color=COLORS.get(name, 'gray'),
                    linestyle=LINESTYLES.get(name, '-'),
                    linewidth=1.5)
        ax.set_xlabel('Time (ms)', fontsize=12)
        ax.set_ylabel(ylabel, fontsize=12)
        ax.set_title(title, fontsize=14, fontweight='bold')
        ax.legend(loc='best', fontsize=9)
        ax.grid(True, alpha=0.3)
    
    plt.suptitle('TRPA1: All Ionic Currents Comparison', fontsize=16, fontweight='bold', y=1.02)
    plt.tight_layout()
    
    save_path = output_dir / 'trpa1_all_currents_combined.png'
    plt.savefig(save_path, dpi=150, bbox_inches='tight')
    plt.close()
    print(f"  ✓ Saved: trpa1_all_currents_combined.png")
    return save_path

def create_inflammatory_markers_plot(data, output_dir):
    """Create subplot with inflammatory markers (NFkB, TNFa, IL1b)."""
    fig, axes = plt.subplots(1, 3, figsize=(18, 5))
    
    markers = [
        ('NFkB', 'NF-κB Activation', 'NF-κB', axes[0]),
        ('TNFa', 'TNF-α', 'TNF-α', axes[1]),
        ('IL1b', 'IL-1β', 'IL-1β', axes[2]),
    ]
    
    for col, ylabel, title, ax in markers:
        for name, df in data.items():
            ax.plot(df['t'], df[col], 
                    label=name, 
                    color=COLORS.get(name, 'gray'),
                    linestyle=LINESTYLES.get(name, '-'),
                    linewidth=1.5)
        ax.set_xlabel('Time (ms)', fontsize=12)
        ax.set_ylabel(ylabel, fontsize=12)
        ax.set_title(title, fontsize=14, fontweight='bold')
        ax.legend(loc='best', fontsize=9)
        ax.grid(True, alpha=0.3)
    
    plt.suptitle('TRPA1: Inflammatory Response Markers', fontsize=16, fontweight='bold', y=1.02)
    plt.tight_layout()
    
    save_path = output_dir / 'trpa1_inflammatory_markers.png'
    plt.savefig(save_path, dpi=150, bbox_inches='tight')
    plt.close()
    print(f"  ✓ Saved: trpa1_inflammatory_markers.png")
    return save_path

def create_calcium_signaling_plot(data, output_dir):
    """Create subplot showing calcium dynamics and channel gating."""
    fig, axes = plt.subplots(2, 2, figsize=(14, 10))
    
    panels = [
        ('Ca_i', '[Ca²⁺]ᵢ (mM)', 'Intracellular Calcium', axes[0, 0]),
        ('Po', 'Open Probability', 'TRPA1 Open Probability', axes[0, 1]),
        ('itrpa1', 'iTRPA1 (mA/cm²)', 'TRPA1 Current', axes[1, 0]),
        ('ica', 'iCa (mA/cm²)', 'Calcium Current', axes[1, 1]),
    ]
    
    for col, ylabel, title, ax in panels:
        for name, df in data.items():
            ax.plot(df['t'], df[col], 
                    label=name, 
                    color=COLORS.get(name, 'gray'),
                    linestyle=LINESTYLES.get(name, '-'),
                    linewidth=1.5)
        ax.set_xlabel('Time (ms)', fontsize=12)
        ax.set_ylabel(ylabel, fontsize=12)
        ax.set_title(title, fontsize=14, fontweight='bold')
        ax.legend(loc='best', fontsize=9)
        ax.grid(True, alpha=0.3)
    
    plt.suptitle('TRPA1: Calcium Signaling Dynamics', fontsize=16, fontweight='bold', y=1.02)
    plt.tight_layout()
    
    save_path = output_dir / 'trpa1_calcium_signaling.png'
    plt.savefig(save_path, dpi=150, bbox_inches='tight')
    plt.close()
    print(f"  ✓ Saved: trpa1_calcium_signaling.png")
    return save_path

def compute_and_save_statistics(data, output_dir):
    """Compute and save statistics."""
    stats = []
    for name, df in data.items():
        stat = {
            'Cell_Model': name,
            'iTRPA1_max': round(df['itrpa1'].max(), 5),
            'iTRPA1_min': round(df['itrpa1'].min(), 5),
            'iCa_max': round(df['ica'].max(), 5),
            'iCa_min': round(df['ica'].min(), 5),
            'iNa_max': round(df['ina'].max(), 5),
            'iNa_min': round(df['ina'].min(), 5),
            'iK_max': round(df['ik'].max(), 5),
            'iK_min': round(df['ik'].min(), 5),
            'Po_max': round(df['Po'].max(), 5),
            'Po_mean': round(df['Po'].mean(), 5),
            'Ca_i_max': round(df['Ca_i'].max(), 8),
            'Ca_i_min': round(df['Ca_i'].min(), 8),
            'NFkB_max': round(df['NFkB'].max(), 5),
            'TNFa_max': round(df['TNFa'].max(), 5),
            'IL1b_max': round(df['IL1b'].max(), 5),
            'OxStress_max': round(df['OxStress'].max(), 5),
        }
        stats.append(stat)
    
    stats_df = pd.DataFrame(stats)
    save_path = output_dir / 'trpa1_statistics.csv'
    stats_df.to_csv(save_path, index=False)
    print(f"\n  ✓ Statistics saved: trpa1_statistics.csv")
    return stats_df

# =============================================================================
# MAIN
# =============================================================================

def main():
    print("=" * 60)
    print("TRPA1 Analysis - One Plot Per Variable")
    print("=" * 60)
    
    # Output directory
    output_dir = Path("trpa1_plots")
    output_dir.mkdir(exist_ok=True)
    
    # Load data
    print("\n[1] Loading datasets...")
    data = load_all_datasets(BASE_PATH, DATASETS)
    
    if not data:
        print("No data loaded!")
        return
    
    # Statistics
    print("\n[2] Computing statistics...")
    stats_df = compute_and_save_statistics(data, output_dir)
    print("\n" + stats_df.to_string(index=False))
    
    # Generate plots
    print("\n[3] Generating individual plots...")
    create_all_plots(data, output_dir)
    
    print("\n[4] Generating combined plots...")
    create_combined_currents_plot(data, output_dir)
    create_inflammatory_markers_plot(data, output_dir)
    create_calcium_signaling_plot(data, output_dir)
    
    print("\n" + "=" * 60)
    print(f"Done! All files saved in: {output_dir}/")
    print("=" * 60)

if __name__ == "__main__":
    main()