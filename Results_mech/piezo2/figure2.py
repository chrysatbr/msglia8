# -*- coding: utf-8 -*-
"""
Created on Tue Jan  6 20:13:09 2026

@author: tsimp
"""

# -*- coding: utf-8 -*-
"""
Created on Tue Jan  6 19:32:38 2026

@author: tsimp
"""

#!/usr/bin/env python3
"""
Piezo2 Microglia Analysis: Physiology vs Pathology
===================================================
Publication-quality figures for Nature-level journal.

Physiology: Ohgomori models (homeostatic microglia)
Pathology: Tsirka models (activated/reactive microglia)

Columns:
1. t (ms), 2. mforce, 3. ipiezo, 4. v (mV), 5. ica, 6. ina, 7. ik, 8. Po, 9. scaled_density
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from pathlib import Path
import matplotlib.patches as mpatches

# =============================================================================
# CONFIGURATION
# =============================================================================

BASE_PATH = Path("C:/Users/tsimp/msglia1-main/Results_mech/piezo2")

# Separate datasets by condition
PHYSIOLOGY = {
    "Ohgomori 100.1": "ohgomori 100.1/2500ms (real time 8.79s)/Piezo2_dynamics.txt",  # Note: file named Piezo1
    "Ohgomori 100.6": "ohgomori 100.6/2500ms (real time 4s)/Piezo2_dynamics.txt",     # Note: file named Piezo1
    "Ohgomori 15": "ohgomori 15/2500ms (real time 1.98s)/Piezo2_dynamics.txt",
}

PATHOLOGY = {
    "Tsirka M23": "m23_tsirka/2500ms (real time 0.45s)/Piezo2_dynamics.txt",
    "Tsirka M30": "m30_tssirka/2500ms (real 0.23s)/Piezo2_dynamics.txt",
    "Tsirka M32": "m32_tsirka/2500ms (real 0.3s)/Piezo2_dynamics.txt",
}

COLUMNS = ['t', 'mforce', 'ipiezo', 'v', 'ica', 'ina', 'ik', 'Po', 'scaled_density']

# Nature-style color scheme
PHYSIOLOGY_COLORS = {
    "Ohgomori 100.1": "#2166ac",  # dark blue
    "Ohgomori 100.6": "#67a9cf",  # medium blue
    "Ohgomori 15": "#d1e5f0",     # light blue
}

PATHOLOGY_COLORS = {
    "Tsirka M23": "#b2182b",  # dark red
    "Tsirka M30": "#ef8a62",  # medium red/orange
    "Tsirka M32": "#fddbc7",  # light red/salmon
}

# =============================================================================
# MATPLOTLIB SETTINGS FOR NATURE-STYLE FIGURES
# =============================================================================

plt.rcParams.update({
    'font.family': 'sans-serif',
    'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'],
    'font.size': 8,
    'axes.labelsize': 9,
    'axes.titlesize': 10,
    'axes.titleweight': 'bold',
    'axes.linewidth': 0.8,
    'xtick.labelsize': 8,
    'ytick.labelsize': 8,
    'xtick.major.width': 0.8,
    'ytick.major.width': 0.8,
    'xtick.major.size': 3,
    'ytick.major.size': 3,
    'legend.fontsize': 7,
    'legend.frameon': False,
    'figure.dpi': 300,
    'savefig.dpi': 300,
    'savefig.bbox': 'tight',
    'savefig.pad_inches': 0.05,
})

# =============================================================================
# DATA LOADING
# =============================================================================

def load_dataset(filepath):
    try:
        df = pd.read_csv(filepath, sep='\t', header=None, names=COLUMNS)
        df = df.apply(pd.to_numeric, errors='coerce')
        return df
    except Exception as e:
        print(f"Error: {e}")
        return None

def load_condition(base_path, datasets_dict, condition_name):
    data = {}
    for name, rel_path in datasets_dict.items():
        filepath = base_path / rel_path
        if filepath.exists():
            df = load_dataset(filepath)
            if df is not None:
                data[name] = df
                print(f"  ✓ {name}")
    return data

# =============================================================================
# STATISTICS
# =============================================================================

def compute_group_stats(data_dict):
    """Compute mean and SEM for a group of datasets."""
    if not data_dict:
        return None, None
    
    # Stack all dataframes
    dfs = list(data_dict.values())
    n = len(dfs)
    
    # Create arrays for each variable
    stats = {}
    for col in COLUMNS:
        values = np.array([df[col].values for df in dfs])
        stats[col] = {
            'mean': np.mean(values, axis=0),
            'sem': np.std(values, axis=0) / np.sqrt(n),
            'std': np.std(values, axis=0),
        }
    
    return stats

def compute_summary_metrics(data_dict, condition_name):
    """Compute summary metrics for bar plots."""
    metrics = []
    for name, df in data_dict.items():
        metrics.append({
            'Name': name,
            'Condition': condition_name,
            'V_rest': df['v'].iloc[0],
            'V_final': df['v'].iloc[-1],
            'ΔV': df['v'].iloc[-1] - df['v'].iloc[0],
            'iPiezo_min': df['ipiezo'].min(),
            'iCa_max': df['ica'].max(),
            'iNa_max': df['ina'].max(),
            'iK_min': df['ik'].min(),
            'Po_max': df['Po'].max(),
        })
    return pd.DataFrame(metrics)

# =============================================================================
# NATURE-STYLE FIGURE
# =============================================================================

def create_nature_figure(physio_data, patho_data, output_dir):
    """Create publication-quality multi-panel figure."""
    
    # Compute group statistics
    physio_stats = compute_group_stats(physio_data)
    patho_stats = compute_group_stats(patho_data)
    
    # Time vector
    t = list(physio_data.values())[0]['t'].values
    
    # Create figure with GridSpec
    fig = plt.figure(figsize=(7.2, 8))  # Nature single column = 89mm, double = 183mm
    gs = GridSpec(3, 2, figure=fig, hspace=0.35, wspace=0.35)
    
    # Panel labels
    panel_labels = ['A', 'B', 'C', 'D', 'E', 'F']
    
    # =========================================================================
    # Panel A: Membrane Voltage
    # =========================================================================
    ax_a = fig.add_subplot(gs[0, 0])
    
    # Plot individual traces with transparency
    for name, df in physio_data.items():
        ax_a.plot(df['t'], df['v'], color=PHYSIOLOGY_COLORS[name], 
                  alpha=0.7, linewidth=1, label=name)
    for name, df in patho_data.items():
        ax_a.plot(df['t'], df['v'], color=PATHOLOGY_COLORS[name], 
                  alpha=0.7, linewidth=1, label=name)
    
    ax_a.set_xlabel('Time (ms)')
    ax_a.set_ylabel('Membrane voltage (mV)')
    ax_a.set_title('Membrane Voltage')
    ax_a.text(-0.15, 1.05, 'A', transform=ax_a.transAxes, fontsize=12, fontweight='bold')
    
    # =========================================================================
    # Panel B: Piezo2 Current
    # =========================================================================
    ax_b = fig.add_subplot(gs[0, 1])
    
    for name, df in physio_data.items():
        ax_b.plot(df['t'], df['ipiezo'], color=PHYSIOLOGY_COLORS[name], 
                  alpha=0.7, linewidth=1, label=name)
    for name, df in patho_data.items():
        ax_b.plot(df['t'], df['ipiezo'], color=PATHOLOGY_COLORS[name], 
                  alpha=0.7, linewidth=1, label=name)
    
    ax_b.set_xlabel('Time (ms)')
    ax_b.set_ylabel('$I_{Piezo2}$ (mA/cm²)')
    ax_b.set_title('Piezo2 Current')
    ax_b.text(-0.15, 1.05, 'B', transform=ax_b.transAxes, fontsize=12, fontweight='bold')
    
    # =========================================================================
    # Panel C: Calcium Current
    # =========================================================================
    ax_c = fig.add_subplot(gs[1, 0])
    
    for name, df in physio_data.items():
        ax_c.plot(df['t'], df['ica'], color=PHYSIOLOGY_COLORS[name], 
                  alpha=0.7, linewidth=1, label=name)
    for name, df in patho_data.items():
        ax_c.plot(df['t'], df['ica'], color=PATHOLOGY_COLORS[name], 
                  alpha=0.7, linewidth=1, label=name)
    
    ax_c.set_xlabel('Time (ms)')
    ax_c.set_ylabel('$I_{Ca}$ (mA/cm²)')
    ax_c.set_title('Calcium Current')
    ax_c.text(-0.15, 1.05, 'C', transform=ax_c.transAxes, fontsize=12, fontweight='bold')
    
    # =========================================================================
    # Panel D: Potassium Current
    # =========================================================================
    ax_d = fig.add_subplot(gs[1, 1])
    
    for name, df in physio_data.items():
        ax_d.plot(df['t'], df['ik'], color=PHYSIOLOGY_COLORS[name], 
                  alpha=0.7, linewidth=1, label=name)
    for name, df in patho_data.items():
        ax_d.plot(df['t'], df['ik'], color=PATHOLOGY_COLORS[name], 
                  alpha=0.7, linewidth=1, label=name)
    
    ax_d.set_xlabel('Time (ms)')
    ax_d.set_ylabel('$I_{K}$ (mA/cm²)')
    ax_d.set_title('Potassium Current')
    ax_d.text(-0.15, 1.05, 'D', transform=ax_d.transAxes, fontsize=12, fontweight='bold')
    
    # =========================================================================
    # Panel E: Sodium Current
    # =========================================================================
    ax_e = fig.add_subplot(gs[2, 0])
    
    for name, df in physio_data.items():
        ax_e.plot(df['t'], df['ina'], color=PHYSIOLOGY_COLORS[name], 
                  alpha=0.7, linewidth=1, label=name)
    for name, df in patho_data.items():
        ax_e.plot(df['t'], df['ina'], color=PATHOLOGY_COLORS[name], 
                  alpha=0.7, linewidth=1, label=name)
    
    ax_e.set_xlabel('Time (ms)')
    ax_e.set_ylabel('$I_{Na}$ (mA/cm²)')
    ax_e.set_title('Sodium Current')
    ax_e.text(-0.15, 1.05, 'E', transform=ax_e.transAxes, fontsize=12, fontweight='bold')
    
    # =========================================================================
    # Panel F: Open Probability
    # =========================================================================
    ax_f = fig.add_subplot(gs[2, 1])
    
    for name, df in physio_data.items():
        ax_f.plot(df['t'], df['Po'], color=PHYSIOLOGY_COLORS[name], 
                  alpha=0.7, linewidth=1, label=name)
    for name, df in patho_data.items():
        ax_f.plot(df['t'], df['Po'], color=PATHOLOGY_COLORS[name], 
                  alpha=0.7, linewidth=1, label=name)
    
    ax_f.set_xlabel('Time (ms)')
    ax_f.set_ylabel('Open Probability ($P_o$)')
    ax_f.set_title('Channel Gating')
    ax_f.text(-0.15, 1.05, 'F', transform=ax_f.transAxes, fontsize=12, fontweight='bold')
    
    # =========================================================================
    # Create unified legend
    # =========================================================================
    # Create custom legend handles
    physio_patch = mpatches.Patch(color='#2166ac', alpha=0.7, label='Physiology (Ohgomori)')
    patho_patch = mpatches.Patch(color='#b2182b', alpha=0.7, label='Pathology (Tsirka)')
    
    fig.legend(handles=[physio_patch, patho_patch], 
               loc='upper center', bbox_to_anchor=(0.5, 0.98),
               ncol=2, frameon=False, fontsize=9)
    
    # Save figure
    save_path = output_dir / 'Figure_Piezo2_Physiology_vs_Pathology.png'
    plt.savefig(save_path, dpi=300, bbox_inches='tight', facecolor='white')
    save_path_pdf = output_dir / 'Figure_Piezo2_Physiology_vs_Pathology.pdf'
    plt.savefig(save_path_pdf, bbox_inches='tight', facecolor='white')
    plt.close()
    
    print(f"\n✓ Saved: {save_path.name}")
    print(f"✓ Saved: {save_path_pdf.name}")
    
    return save_path

def create_bar_comparison_figure(physio_data, patho_data, output_dir):
    """Create bar plot comparison of key metrics."""
    
    # Compute metrics
    physio_metrics = compute_summary_metrics(physio_data, 'Physiology')
    patho_metrics = compute_summary_metrics(patho_data, 'Pathology')
    all_metrics = pd.concat([physio_metrics, patho_metrics])
    
    # Select only numeric columns for groupby
    numeric_cols = ['V_rest', 'V_final', 'ΔV', 'iPiezo_min', 'iCa_max', 'iNa_max', 'iK_min', 'Po_max']
    grouped = all_metrics.groupby('Condition')[numeric_cols].agg(['mean', 'std']).reset_index()
    
    fig, axes = plt.subplots(2, 3, figsize=(7.2, 5))
    
    metrics_to_plot = [
        ('V_rest', 'Resting Potential\n(mV)', axes[0, 0]),
        ('ΔV', 'Voltage Change\n(mV)', axes[0, 1]),
        ('iPiezo_min', 'Peak $I_{Piezo2}$\n(mA/cm²)', axes[0, 2]),
        ('iCa_max', 'Peak $I_{Ca}$\n(mA/cm²)', axes[1, 0]),
        ('iNa_max', 'Peak $I_{Na}$\n(mA/cm²)', axes[1, 1]),
        ('iK_min', 'Peak $I_{K}$\n(mA/cm²)', axes[1, 2]),
    ]
    
    colors = ['#2166ac', '#b2182b']  # Physiology, Pathology
    
    for metric, ylabel, ax in metrics_to_plot:
        means = [physio_metrics[metric].mean(), patho_metrics[metric].mean()]
        stds = [physio_metrics[metric].std(), patho_metrics[metric].std()]
        
        bars = ax.bar(['Physiology', 'Pathology'], means, yerr=stds, 
                      color=colors, capsize=3, alpha=0.8, edgecolor='black', linewidth=0.5)
        ax.set_ylabel(ylabel)
        ax.tick_params(axis='x', rotation=0)
        
        # Add individual data points
        x_physio = np.random.normal(0, 0.05, len(physio_metrics))
        ax.scatter(x_physio, physio_metrics[metric], color='black', s=15, alpha=0.6, zorder=5)
        x_patho = np.random.normal(1, 0.05, len(patho_metrics))
        ax.scatter(x_patho, patho_metrics[metric], color='black', s=15, alpha=0.6, zorder=5)
    
    # Add panel labels
    for idx, ax in enumerate(axes.flat):
        label = chr(65 + idx)  # A, B, C, ...
        ax.text(-0.2, 1.05, label, transform=ax.transAxes, fontsize=12, fontweight='bold')
    
    plt.suptitle('Piezo2: Physiology vs Pathology - Quantitative Comparison', 
                 fontsize=11, fontweight='bold', y=1.02)
    plt.tight_layout()
    
    save_path = output_dir / 'Figure_Piezo2_BarComparison.png'
    plt.savefig(save_path, dpi=300, bbox_inches='tight', facecolor='white')
    save_path_pdf = output_dir / 'Figure_Piezo2_BarComparison.pdf'
    plt.savefig(save_path_pdf, bbox_inches='tight', facecolor='white')
    plt.close()
    
    print(f"✓ Saved: {save_path.name}")
    print(f"✓ Saved: {save_path_pdf.name}")
    
    return save_path

def create_mean_sem_figure(physio_data, patho_data, output_dir):
    """Create figure with mean ± SEM for each condition."""
    
    # Compute group statistics
    physio_stats = compute_group_stats(physio_data)
    patho_stats = compute_group_stats(patho_data)
    
    t = list(physio_data.values())[0]['t'].values
    
    fig = plt.figure(figsize=(7.2, 8))
    gs = GridSpec(3, 2, figure=fig, hspace=0.35, wspace=0.35)
    
    panels = [
        ('v', 'Membrane voltage (mV)', 'Membrane Voltage', gs[0, 0], 'A'),
        ('ipiezo', '$I_{Piezo2}$ (mA/cm²)', 'Piezo2 Current', gs[0, 1], 'B'),
        ('ica', '$I_{Ca}$ (mA/cm²)', 'Calcium Current', gs[1, 0], 'C'),
        ('ik', '$I_{K}$ (mA/cm²)', 'Potassium Current', gs[1, 1], 'D'),
        ('ina', '$I_{Na}$ (mA/cm²)', 'Sodium Current', gs[2, 0], 'E'),
        ('Po', 'Open Probability ($P_o$)', 'Channel Gating', gs[2, 1], 'F'),
    ]
    
    for col, ylabel, title, gs_pos, label in panels:
        ax = fig.add_subplot(gs_pos)
        
        # Physiology - mean ± SEM
        mean_p = physio_stats[col]['mean']
        sem_p = physio_stats[col]['sem']
        ax.plot(t, mean_p, color='#2166ac', linewidth=1.5, label='Physiology')
        ax.fill_between(t, mean_p - sem_p, mean_p + sem_p, color='#2166ac', alpha=0.2)
        
        # Pathology - mean ± SEM
        mean_t = patho_stats[col]['mean']
        sem_t = patho_stats[col]['sem']
        ax.plot(t, mean_t, color='#b2182b', linewidth=1.5, label='Pathology')
        ax.fill_between(t, mean_t - sem_t, mean_t + sem_t, color='#b2182b', alpha=0.2)
        
        ax.set_xlabel('Time (ms)')
        ax.set_ylabel(ylabel)
        ax.set_title(title)
        ax.text(-0.15, 1.05, label, transform=ax.transAxes, fontsize=12, fontweight='bold')
        
        if label == 'A':
            ax.legend(loc='best', fontsize=8)
    
    # Title
    fig.suptitle('Piezo2 Dynamics: Physiology vs Pathology (Mean ± SEM)', 
                 fontsize=11, fontweight='bold', y=0.98)
    
    save_path = output_dir / 'Figure_Piezo2_MeanSEM.png'
    plt.savefig(save_path, dpi=300, bbox_inches='tight', facecolor='white')
    save_path_pdf = output_dir / 'Figure_Piezo2_MeanSEM.pdf'
    plt.savefig(save_path_pdf, bbox_inches='tight', facecolor='white')
    plt.close()
    
    print(f"✓ Saved: {save_path.name}")
    print(f"✓ Saved: {save_path_pdf.name}")
    
    return save_path

# =============================================================================
# MAIN
# =============================================================================

def main():
    print("=" * 60)
    print("Piezo2: Physiology vs Pathology Analysis")
    print("Nature-Quality Figures")
    print("=" * 60)
    
    output_dir = Path("piezo2_nature_figures")
    output_dir.mkdir(exist_ok=True)
    
    # Load data
    print("\n[1] Loading Physiology (Ohgomori) datasets...")
    physio_data = load_condition(BASE_PATH, PHYSIOLOGY, "Physiology")
    
    print("\n[2] Loading Pathology (Tsirka) datasets...")
    patho_data = load_condition(BASE_PATH, PATHOLOGY, "Pathology")
    
    if not physio_data or not patho_data:
        print("Error loading data!")
        return
    
    # Generate figures
    print("\n[3] Generating Nature-style figures...")
    create_nature_figure(physio_data, patho_data, output_dir)
    create_mean_sem_figure(physio_data, patho_data, output_dir)
    create_bar_comparison_figure(physio_data, patho_data, output_dir)
    
    # Save statistics
    print("\n[4] Saving statistics...")
    physio_metrics = compute_summary_metrics(physio_data, 'Physiology')
    patho_metrics = compute_summary_metrics(patho_data, 'Pathology')
    all_metrics = pd.concat([physio_metrics, patho_metrics])
    all_metrics.to_csv(output_dir / 'Piezo2_statistics.csv', index=False)
    print(f"✓ Saved: Piezo2_statistics.csv")
    
    print("\n" + "=" * 60)
    print(f"Complete! Files saved in: {output_dir}/")
    print("=" * 60)

if __name__ == "__main__":
    main()