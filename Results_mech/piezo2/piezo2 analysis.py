# -*- coding: utf-8 -*-
"""
Created on Tue Jan  6 20:11:53 2026

@author: tsimp
"""

# -*- coding: utf-8 -*-
"""
Created on Tue Jan  6 19:24:26 2026

@author: tsimp
"""

#!/usr/bin/env python3
"""
Piezo2 Microglia Simulation Analysis
=====================================
One plot per variable with all cell models overlaid.

Columns:
1. t (ms)           - Time
2. mforce           - Mechanical force
3. ipiezo           - Piezo2 channel current
4. v (mV)           - Membrane voltage
5. ica              - Calcium current
6. ina              - Sodium current
7. ik               - Potassium current
8. Po               - Open probability
9. scaled_density   - Channel density
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path

# =============================================================================
# CONFIGURATION
# =============================================================================

BASE_PATH = Path("C:/Users/tsimp/msglia1-main/Results_mech/piezo2")

DATASETS = {
    "m23_tsirka": "m23_tsirka/2500ms (real time 0.45s)/Piezo2_dynamics.txt",
    "m30_tsirka": "m30_tssirka/2500ms (real 0.23s)/Piezo2_dynamics.txt",
    "m32_tsirka": "m32_tsirka/2500ms (real 0.3s)/Piezo2_dynamics.txt",
    "ohgomori_100.1": "ohgomori 100.1/2500ms (real time 8.79s)/Piezo2_dynamics.txt",  # Note: file named Piezo1
    "ohgomori_100.6": "ohgomori 100.6/2500ms (real time 4s)/Piezo2_dynamics.txt",     # Note: file named Piezo1
    "ohgomori_15": "ohgomori 15/2500ms (real time 1.98s)/Piezo2_dynamics.txt",
}

COLUMNS = ['t', 'mforce', 'ipiezo', 'v', 'ica', 'ina', 'ik', 'Po', 'scaled_density']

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
    """Load a single dataset."""
    try:
        df = pd.read_csv(filepath, sep='\t', header=None, names=COLUMNS)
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
        ('v', 'Membrane Voltage (mV)', 'Piezo2: Membrane Voltage - All Cells', 'piezo2_voltage.png'),
        ('ipiezo', 'iPiezo2 (mA/cm²)', 'Piezo2: Channel Current - All Cells', 'piezo2_ipiezo.png'),
        ('ica', 'iCa (mA/cm²)', 'Piezo2: Calcium Current - All Cells', 'piezo2_ica.png'),
        ('ina', 'iNa (mA/cm²)', 'Piezo2: Sodium Current - All Cells', 'piezo2_ina.png'),
        ('ik', 'iK (mA/cm²)', 'Piezo2: Potassium Current - All Cells', 'piezo2_ik.png'),
        ('Po', 'Open Probability', 'Piezo2: Open Probability - All Cells', 'piezo2_Po.png'),
        ('mforce', 'Mechanical Force', 'Piezo2: Mechanical Force - All Cells', 'piezo2_force.png'),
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
        ('ipiezo', 'iPiezo2 (mA/cm²)', 'Piezo2 Current', axes[0, 0]),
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
    
    plt.suptitle('Piezo2: All Ionic Currents Comparison', fontsize=16, fontweight='bold', y=1.02)
    plt.tight_layout()
    
    save_path = output_dir / 'piezo2_all_currents_combined.png'
    plt.savefig(save_path, dpi=150, bbox_inches='tight')
    plt.close()
    print(f"  ✓ Saved: piezo2_all_currents_combined.png")
    return save_path

def create_voltage_and_po_plot(data, output_dir):
    """Create side-by-side voltage and Po plot."""
    fig, axes = plt.subplots(1, 2, figsize=(16, 6))
    
    # Voltage
    for name, df in data.items():
        axes[0].plot(df['t'], df['v'], 
                     label=name, 
                     color=COLORS.get(name, 'gray'),
                     linestyle=LINESTYLES.get(name, '-'),
                     linewidth=1.8)
    axes[0].set_xlabel('Time (ms)', fontsize=14)
    axes[0].set_ylabel('Membrane Voltage (mV)', fontsize=14)
    axes[0].set_title('Membrane Voltage', fontsize=14, fontweight='bold')
    axes[0].legend(loc='best', fontsize=10)
    axes[0].grid(True, alpha=0.3)
    
    # Open Probability
    for name, df in data.items():
        axes[1].plot(df['t'], df['Po'], 
                     label=name, 
                     color=COLORS.get(name, 'gray'),
                     linestyle=LINESTYLES.get(name, '-'),
                     linewidth=1.8)
    axes[1].set_xlabel('Time (ms)', fontsize=14)
    axes[1].set_ylabel('Open Probability (Po)', fontsize=14)
    axes[1].set_title('Channel Open Probability', fontsize=14, fontweight='bold')
    axes[1].legend(loc='best', fontsize=10)
    axes[1].grid(True, alpha=0.3)
    
    plt.suptitle('Piezo2: Voltage & Gating Dynamics', fontsize=16, fontweight='bold', y=1.02)
    plt.tight_layout()
    
    save_path = output_dir / 'piezo2_voltage_and_Po.png'
    plt.savefig(save_path, dpi=150, bbox_inches='tight')
    plt.close()
    print(f"  ✓ Saved: piezo2_voltage_and_Po.png")
    return save_path

def compute_and_save_statistics(data, output_dir):
    """Compute and save statistics."""
    stats = []
    for name, df in data.items():
        stat = {
            'Cell_Model': name,
            'V_rest_mV': round(df['v'].iloc[0], 3),
            'V_final_mV': round(df['v'].iloc[-1], 3),
            'V_min_mV': round(df['v'].min(), 3),
            'V_max_mV': round(df['v'].max(), 3),
            'iPiezo_max': round(df['ipiezo'].max(), 5),
            'iPiezo_min': round(df['ipiezo'].min(), 5),
            'iCa_max': round(df['ica'].max(), 5),
            'iNa_max': round(df['ina'].max(), 5),
            'iNa_min': round(df['ina'].min(), 5),
            'iK_max': round(df['ik'].max(), 5),
            'iK_min': round(df['ik'].min(), 5),
            'Po_max': round(df['Po'].max(), 5),
            'Po_mean': round(df['Po'].mean(), 5),
            'Force_max': round(df['mforce'].max(), 3),
        }
        stats.append(stat)
    
    stats_df = pd.DataFrame(stats)
    save_path = output_dir / 'piezo2_statistics.csv'
    stats_df.to_csv(save_path, index=False)
    print(f"\n  ✓ Statistics saved: piezo2_statistics.csv")
    return stats_df

# =============================================================================
# MAIN
# =============================================================================

def main():
    print("=" * 60)
    print("Piezo2 Analysis - One Plot Per Variable")
    print("=" * 60)
    
    # Output directory
    output_dir = Path("piezo2_plots")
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
    create_voltage_and_po_plot(data, output_dir)
    
    print("\n" + "=" * 60)
    print(f"Done! All files saved in: {output_dir}/")
    print("=" * 60)

if __name__ == "__main__":
    main()