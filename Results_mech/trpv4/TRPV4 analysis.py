# -*- coding: utf-8 -*-
"""
Created on Wed Jan  7 17:16:46 2026

@author: tsimp
"""

#!/usr/bin/env python3
"""
TRPV4 Microglia Simulation Analysis
=====================================
One plot per variable with all cell models overlaid.

Columns (from file header):
1. time (ms)        - Time
2. TNFa (pg/ml)     - TNF-α cytokine
3. TRPV4_expr       - TRPV4 expression level
4. open_prob        - Open Probability (Po)
5. NFkB             - NF-κB activation
6. Cldn5            - Claudin-5 (tight junction protein)
7. ICAM1            - Intercellular Adhesion Molecule 1
8. CCL2             - C-C Motif Chemokine Ligand 2 (MCP-1)
9. iCa              - Calcium current
10. iNa             - Sodium current
11. iK              - Potassium current
12. iTRPV4          - TRPV4 channel current
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path

# =============================================================================
# CONFIGURATION
# =============================================================================

BASE_PATH = Path("C:/Users/tsimp/msglia1-main/Results_mech/trpv4")

DATASETS = {
    "m23_tsirka": "m23_tsirka/2500ms (real time 1.8s)/TRPV4_microglia_dynamics.txt",
    "m30_tsirka": "m30_tssirka/2500ms (real time 1s)/TRPV4_microglia_dynamics.txt",
    "m32_tsirka": "m32_tsirka/2500ms (real time 1.2s)/TRPV4_microglia_dynamics.txt",
    "ohgomori_100.1": "ohgomori 100.1/2500ms (real time 31s)/TRPV4_microglia_dynamics.txt",
    "ohgomori_100.6": "ohgomori 100.6/2500ms (real time 18.25s)/TRPV4_microglia_dynamics.txt",
    "ohgomori_15": "ohgomori 15/2500ms (real time 9s)/TRPV4_microglia_dynamics.txt",
}

# Column names matching the file header
COLUMNS = ['t', 'TNFa', 'TRPV4_expr', 'Po', 'NFkB', 'Cldn5', 'ICAM1', 'CCL2', 'ica', 'ina', 'ik', 'itrpv4']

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
    """Load a single TRPV4 dataset (has header lines starting with #)."""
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
        ('itrpv4', 'iTRPV4 (mA/cm²)', 'TRPV4: Channel Current - All Cells', 'trpv4_itrpv4.png'),
        ('ica', 'iCa (mA/cm²)', 'TRPV4: Calcium Current - All Cells', 'trpv4_ica.png'),
        ('ina', 'iNa (mA/cm²)', 'TRPV4: Sodium Current - All Cells', 'trpv4_ina.png'),
        ('ik', 'iK (mA/cm²)', 'TRPV4: Potassium Current - All Cells', 'trpv4_ik.png'),
        ('Po', 'Open Probability', 'TRPV4: Open Probability - All Cells', 'trpv4_Po.png'),
        ('TRPV4_expr', 'TRPV4 Expression', 'TRPV4: Channel Expression - All Cells', 'trpv4_expression.png'),
        ('NFkB', 'NF-κB Activation', 'TRPV4: NF-κB Signaling - All Cells', 'trpv4_nfkb.png'),
        ('TNFa', 'TNF-α (pg/ml)', 'TRPV4: TNF-α Expression - All Cells', 'trpv4_tnfa.png'),
        ('Cldn5', 'Claudin-5', 'TRPV4: Claudin-5 (Tight Junction) - All Cells', 'trpv4_claudin5.png'),
        ('ICAM1', 'ICAM-1', 'TRPV4: ICAM-1 Expression - All Cells', 'trpv4_icam1.png'),
        ('CCL2', 'CCL2 (MCP-1)', 'TRPV4: CCL2/MCP-1 Expression - All Cells', 'trpv4_ccl2.png'),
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
        ('itrpv4', 'iTRPV4 (mA/cm²)', 'TRPV4 Current', axes[0, 0]),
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
    
    plt.suptitle('TRPV4: All Ionic Currents Comparison', fontsize=16, fontweight='bold', y=1.02)
    plt.tight_layout()
    
    save_path = output_dir / 'trpv4_all_currents_combined.png'
    plt.savefig(save_path, dpi=150, bbox_inches='tight')
    plt.close()
    print(f"  ✓ Saved: trpv4_all_currents_combined.png")
    return save_path

def create_inflammatory_markers_plot(data, output_dir):
    """Create subplot with inflammatory and adhesion markers."""
    fig, axes = plt.subplots(2, 3, figsize=(18, 10))
    
    markers = [
        ('NFkB', 'NF-κB Activation', 'NF-κB', axes[0, 0]),
        ('TNFa', 'TNF-α (pg/ml)', 'TNF-α', axes[0, 1]),
        ('ICAM1', 'ICAM-1', 'ICAM-1', axes[0, 2]),
        ('CCL2', 'CCL2 (MCP-1)', 'CCL2/MCP-1', axes[1, 0]),
        ('Cldn5', 'Claudin-5', 'Claudin-5', axes[1, 1]),
        ('TRPV4_expr', 'TRPV4 Expression', 'TRPV4 Expression', axes[1, 2]),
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
    
    plt.suptitle('TRPV4: Inflammatory & Adhesion Markers', fontsize=16, fontweight='bold', y=1.02)
    plt.tight_layout()
    
    save_path = output_dir / 'trpv4_inflammatory_markers.png'
    plt.savefig(save_path, dpi=150, bbox_inches='tight')
    plt.close()
    print(f"  ✓ Saved: trpv4_inflammatory_markers.png")
    return save_path

def create_channel_dynamics_plot(data, output_dir):
    """Create subplot showing channel dynamics and gating."""
    fig, axes = plt.subplots(2, 2, figsize=(14, 10))
    
    panels = [
        ('itrpv4', 'iTRPV4 (mA/cm²)', 'TRPV4 Current', axes[0, 0]),
        ('Po', 'Open Probability', 'TRPV4 Open Probability', axes[0, 1]),
        ('TRPV4_expr', 'TRPV4 Expression', 'Channel Expression', axes[1, 0]),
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
    
    plt.suptitle('TRPV4: Channel Dynamics', fontsize=16, fontweight='bold', y=1.02)
    plt.tight_layout()
    
    save_path = output_dir / 'trpv4_channel_dynamics.png'
    plt.savefig(save_path, dpi=150, bbox_inches='tight')
    plt.close()
    print(f"  ✓ Saved: trpv4_channel_dynamics.png")
    return save_path

def compute_and_save_statistics(data, output_dir):
    """Compute and save statistics."""
    stats = []
    for name, df in data.items():
        stat = {
            'Cell_Model': name,
            'iTRPV4_max': round(df['itrpv4'].max(), 5),
            'iTRPV4_min': round(df['itrpv4'].min(), 5),
            'iCa_max': round(df['ica'].max(), 5),
            'iCa_min': round(df['ica'].min(), 5),
            'iNa_max': round(df['ina'].max(), 5),
            'iNa_min': round(df['ina'].min(), 5),
            'iK_max': round(df['ik'].max(), 5),
            'iK_min': round(df['ik'].min(), 5),
            'Po_max': round(df['Po'].max(), 5),
            'Po_mean': round(df['Po'].mean(), 5),
            'TRPV4_expr_max': round(df['TRPV4_expr'].max(), 5),
            'NFkB_max': round(df['NFkB'].max(), 8),
            'TNFa_max': round(df['TNFa'].max(), 5),
            'Cldn5_min': round(df['Cldn5'].min(), 5),
            'ICAM1_max': round(df['ICAM1'].max(), 5),
            'CCL2_max': round(df['CCL2'].max(), 5),
        }
        stats.append(stat)
    
    stats_df = pd.DataFrame(stats)
    save_path = output_dir / 'trpv4_statistics.csv'
    stats_df.to_csv(save_path, index=False)
    print(f"\n  ✓ Statistics saved: trpv4_statistics.csv")
    return stats_df

# =============================================================================
# MAIN
# =============================================================================

def main():
    print("=" * 60)
    print("TRPV4 Analysis - One Plot Per Variable")
    print("=" * 60)
    
    # Output directory
    output_dir = Path("trpv4_plots")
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
    create_channel_dynamics_plot(data, output_dir)
    
    print("\n" + "=" * 60)
    print(f"Done! All files saved in: {output_dir}/")
    print("=" * 60)

if __name__ == "__main__":
    main()