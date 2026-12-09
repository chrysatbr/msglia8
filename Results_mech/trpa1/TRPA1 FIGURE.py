#!/usr/bin/env python3
"""
TRPA1 Microglia Analysis: Physiology vs Pathology
===================================================
UPDATED: Now includes Sodium Current (iNa)

Columns: t, OxStress, Ca_i, Po, NFkB, TNFa, IL1b, ica, ina, ik, itrpa1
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

BASE_PATH = Path("C:/Users/tsimp/msglia1-main/Results_mech/trpa1")

PHYSIOLOGY = {
    "Ohgomori 100.1": "ohgomori 100.1/2500ms (real time 10s)/TRPA1_microglia_dynamics.txt",
    "Ohgomori 100.6": "ohgomori 100.6/2500ms (real time 6s)/TRPA1_microglia_dynamics.txt",
    "Ohgomori 15": "ohgomori 15/2500ms (real time 3s)/TRPA1_microglia_dynamics.txt",
}

PATHOLOGY = {
    "Tsirka M23": "m23_tsirka/2500ms (real time 0.7s)/TRPA1_microglia_dynamics.txt",
    "Tsirka M30": "m30_tsirka/2500ms (real time 0.42s)/TRPA1_microglia_dynamics.txt",
    "Tsirka M32": "m32_tsirka/2500ms (real time 0.5s)/TRPA1_microglia_dynamics.txt",
}

COLUMNS = ['t', 'OxStress', 'Ca_i', 'Po', 'NFkB', 'TNFa', 'IL1b', 'ica', 'ina', 'ik', 'itrpa1']

# Nature-style settings
plt.rcParams.update({
    'font.family': 'sans-serif',
    'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'],
    'font.size': 8,
    'axes.labelsize': 9,
    'axes.titlesize': 10,
    'axes.titleweight': 'bold',
    'axes.linewidth': 0.8,
    'axes.spines.top': False,
    'axes.spines.right': False,
    'xtick.labelsize': 8,
    'ytick.labelsize': 8,
    'xtick.major.width': 0.8,
    'ytick.major.width': 0.8,
    'legend.fontsize': 7,
    'legend.frameon': False,
    'figure.dpi': 300,
    'savefig.dpi': 300,
})

# Colors
PHYSIO_COLOR = '#2166ac'
PATHO_COLOR = '#b2182b'

# =============================================================================
# DATA LOADING
# =============================================================================

def load_dataset(filepath):
    """Load TRPA1 dataset."""
    try:
        df = pd.read_csv(filepath, sep=r'\s+', comment='#', header=None, names=COLUMNS)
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
        return None
    
    dfs = list(data_dict.values())
    n = len(dfs)
    
    stats = {}
    for col in COLUMNS:
        values = np.array([df[col].values for df in dfs])
        stats[col] = {
            'mean': np.mean(values, axis=0),
            'sem': np.std(values, axis=0) / np.sqrt(n),
        }
    
    return stats

# =============================================================================
# MAIN FIGURE: 8 PANELS (including iNa)
# =============================================================================

def create_complete_figure(physio_data, patho_data, output_dir):
    """Create figure with ALL currents including sodium."""
    
    physio_stats = compute_group_stats(physio_data)
    patho_stats = compute_group_stats(patho_data)
    
    t = list(physio_data.values())[0]['t'].values
    
    # 4 rows x 2 columns = 8 panels
    fig = plt.figure(figsize=(7.2, 10))
    gs = GridSpec(4, 2, figure=fig, hspace=0.38, wspace=0.35)
    
    panels = [
        ('itrpa1', '$I_{TRPA1}$ (mA/cm²)', 'TRPA1 Current', gs[0, 0], 'A'),
        ('Po', 'Open Probability ($P_o$)', 'Channel Gating', gs[0, 1], 'B'),
        ('ica', '$I_{Ca}$ (mA/cm²)', 'Calcium Current', gs[1, 0], 'C'),
        ('ina', '$I_{Na}$ (mA/cm²)', 'Sodium Current', gs[1, 1], 'D'),  # <-- ADDED!
        ('ik', '$I_{K}$ (mA/cm²)', 'Potassium Current', gs[2, 0], 'E'),
        ('Ca_i', '[Ca²⁺]ᵢ (mM)', 'Intracellular Calcium', gs[2, 1], 'F'),
        ('NFkB', 'NF-κB Activation', 'NF-κB Signaling', gs[3, 0], 'G'),
        ('OxStress', 'Oxidative Stress', 'Oxidative Stress Input', gs[3, 1], 'H'),
    ]
    
    for col, ylabel, title, gs_pos, label in panels:
        ax = fig.add_subplot(gs_pos)
        
        # Physiology - mean ± SEM
        mean_p = physio_stats[col]['mean']
        sem_p = physio_stats[col]['sem']
        ax.plot(t, mean_p, color=PHYSIO_COLOR, linewidth=1.5, label='Physiology')
        ax.fill_between(t, mean_p - sem_p, mean_p + sem_p, color=PHYSIO_COLOR, alpha=0.2)
        
        # Pathology - mean ± SEM
        mean_t = patho_stats[col]['mean']
        sem_t = patho_stats[col]['sem']
        ax.plot(t, mean_t, color=PATHO_COLOR, linewidth=1.5, label='Pathology')
        ax.fill_between(t, mean_t - sem_t, mean_t + sem_t, color=PATHO_COLOR, alpha=0.2)
        
        ax.set_xlabel('Time (ms)')
        ax.set_ylabel(ylabel)
        ax.set_title(title)
        ax.text(-0.15, 1.05, label, transform=ax.transAxes, fontsize=12, fontweight='bold')
        
        if label == 'A':
            ax.legend(loc='best', fontsize=8)
    
    fig.suptitle('TRPA1 Dynamics: Physiology vs Pathology (Mean ± SEM)', 
                 fontsize=11, fontweight='bold', y=0.995)
    
    save_path = output_dir / 'Figure_TRPA1_Complete.png'
    plt.savefig(save_path, dpi=300, bbox_inches='tight', facecolor='white')
    save_path_pdf = output_dir / 'Figure_TRPA1_Complete.pdf'
    plt.savefig(save_path_pdf, bbox_inches='tight', facecolor='white')
    plt.close()
    
    print(f"✓ Saved: {save_path.name}")
    print(f"✓ Saved: {save_path_pdf.name}")
    
    return save_path

# =============================================================================
# CURRENTS-ONLY FIGURE (6 panels - all electrical)
# =============================================================================

def create_currents_figure(physio_data, patho_data, output_dir):
    """Create figure focused on all currents (electrical activity)."""
    
    physio_stats = compute_group_stats(physio_data)
    patho_stats = compute_group_stats(patho_data)
    
    t = list(physio_data.values())[0]['t'].values
    
    # 3 rows x 2 columns = 6 panels for currents
    fig = plt.figure(figsize=(7.2, 8))
    gs = GridSpec(3, 2, figure=fig, hspace=0.38, wspace=0.35)
    
    panels = [
        ('itrpa1', '$I_{TRPA1}$ (mA/cm²)', 'TRPA1 Current', gs[0, 0], 'A'),
        ('Po', 'Open Probability ($P_o$)', 'Channel Gating', gs[0, 1], 'B'),
        ('ica', '$I_{Ca}$ (mA/cm²)', 'Calcium Current', gs[1, 0], 'C'),
        ('ina', '$I_{Na}$ (mA/cm²)', 'Sodium Current', gs[1, 1], 'D'),  # <-- NOW INCLUDED!
        ('ik', '$I_{K}$ (mA/cm²)', 'Potassium Current', gs[2, 0], 'E'),
        ('Ca_i', '[Ca²⁺]ᵢ (mM)', 'Intracellular Calcium', gs[2, 1], 'F'),
    ]
    
    for col, ylabel, title, gs_pos, label in panels:
        ax = fig.add_subplot(gs_pos)
        
        mean_p = physio_stats[col]['mean']
        sem_p = physio_stats[col]['sem']
        ax.plot(t, mean_p, color=PHYSIO_COLOR, linewidth=1.5, label='Physiology')
        ax.fill_between(t, mean_p - sem_p, mean_p + sem_p, color=PHYSIO_COLOR, alpha=0.2)
        
        mean_t = patho_stats[col]['mean']
        sem_t = patho_stats[col]['sem']
        ax.plot(t, mean_t, color=PATHO_COLOR, linewidth=1.5, label='Pathology')
        ax.fill_between(t, mean_t - sem_t, mean_t + sem_t, color=PATHO_COLOR, alpha=0.2)
        
        ax.set_xlabel('Time (ms)')
        ax.set_ylabel(ylabel)
        ax.set_title(title)
        ax.text(-0.15, 1.05, label, transform=ax.transAxes, fontsize=12, fontweight='bold')
        
        if label == 'A':
            ax.legend(loc='best', fontsize=8)
    
    fig.suptitle('TRPA1: Ionic Currents (Mean ± SEM)', 
                 fontsize=11, fontweight='bold', y=0.995)
    
    save_path = output_dir / 'Figure_TRPA1_Currents.png'
    plt.savefig(save_path, dpi=300, bbox_inches='tight', facecolor='white')
    save_path_pdf = output_dir / 'Figure_TRPA1_Currents.pdf'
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
    print("TRPA1: Updated Analysis with Sodium Current")
    print("=" * 60)
    
    output_dir = Path(".")
    
    # Load data
    print("\n[1] Loading Physiology datasets...")
    physio_data = load_condition(BASE_PATH, PHYSIOLOGY, "Physiology")
    
    print("\n[2] Loading Pathology datasets...")
    patho_data = load_condition(BASE_PATH, PATHOLOGY, "Pathology")
    
    if not physio_data or not patho_data:
        print("Error loading data!")
        return
    
    # Generate figures
    print("\n[3] Generating figures...")
    create_complete_figure(physio_data, patho_data, output_dir)
    create_currents_figure(physio_data, patho_data, output_dir)
    
    print("\n" + "=" * 60)
    print("Complete!")
    print("=" * 60)

if __name__ == "__main__":
    main()