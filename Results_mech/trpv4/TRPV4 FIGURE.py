#!/usr/bin/env python3
"""
TRPV4 Microglia Analysis: COMPLETE Figure
==========================================
Includes ALL variables: iNa, CCL2, ICAM1, etc.

Columns: t, TNFa, TRPV4_expr, Po, NFkB, Cldn5, ICAM1, CCL2, ica, ina, ik, itrpv4
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from pathlib import Path

# =============================================================================
# CONFIGURATION
# =============================================================================

BASE_PATH = Path("C:/Users/tsimp/msglia1-main/Results_mech/trpv4")

PHYSIOLOGY = {
    "Ohgomori 100.1": "ohgomori 100.1/2500ms (real time 31s)/TRPV4_microglia_dynamics.txt",
    "Ohgomori 100.6": "ohgomori 100.6/2500ms (real time 18.25s)/TRPV4_microglia_dynamics.txt",
    "Ohgomori 15": "ohgomori 15/2500ms (real time 9s)/TRPV4_microglia_dynamics.txt",
}

PATHOLOGY = {
    "Tsirka M23": "m23_tsirka/2500ms (real time 1.8s)/TRPV4_microglia_dynamics.txt",
    "Tsirka M30": "m30_tssirka/2500ms (real time 1s)/TRPV4_microglia_dynamics.txt",
    "Tsirka M32": "m32_tsirka/2500ms (real time 1.2s)/TRPV4_microglia_dynamics.txt",
}

COLUMNS = ['t', 'TNFa', 'TRPV4_expr', 'Po', 'NFkB', 'Cldn5', 'ICAM1', 'CCL2', 'ica', 'ina', 'ik', 'itrpv4']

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
    'legend.fontsize': 7,
    'legend.frameon': False,
    'figure.dpi': 300,
    'savefig.dpi': 300,
})

PHYSIO_COLOR = '#2166ac'
PATHO_COLOR = '#b2182b'

# =============================================================================
# DATA LOADING
# =============================================================================

def load_dataset(filepath):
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

def compute_group_stats(data_dict):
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
# FIGURE 1: ALL IONIC CURRENTS (6 panels)
# =============================================================================

def create_currents_figure(physio_data, patho_data, output_dir):
    """All ionic currents including sodium."""
    
    physio_stats = compute_group_stats(physio_data)
    patho_stats = compute_group_stats(patho_data)
    t = list(physio_data.values())[0]['t'].values
    
    fig = plt.figure(figsize=(7.2, 8))
    gs = GridSpec(3, 2, figure=fig, hspace=0.38, wspace=0.35)
    
    panels = [
        ('itrpv4', '$I_{TRPV4}$ (mA/cm²)', 'TRPV4 Current', gs[0, 0], 'A'),
        ('Po', 'Open Probability ($P_o$)', 'Channel Gating', gs[0, 1], 'B'),
        ('ica', '$I_{Ca}$ (mA/cm²)', 'Calcium Current', gs[1, 0], 'C'),
        ('ina', '$I_{Na}$ (mA/cm²)', 'Sodium Current', gs[1, 1], 'D'),  # ADDED
        ('ik', '$I_{K}$ (mA/cm²)', 'Potassium Current', gs[2, 0], 'E'),
        ('TNFa', 'TNF-α (pg/ml)', 'TNF-α Input', gs[2, 1], 'F'),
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
    
    fig.suptitle('TRPV4: Ionic Currents (Mean ± SEM)', fontsize=11, fontweight='bold', y=0.995)
    
    plt.savefig(output_dir / 'Figure_TRPV4_Currents.png', dpi=300, bbox_inches='tight', facecolor='white')
    plt.savefig(output_dir / 'Figure_TRPV4_Currents.pdf', bbox_inches='tight', facecolor='white')
    plt.close()
    print("✓ Figure_TRPV4_Currents")

# =============================================================================
# FIGURE 2: BBB MARKERS (6 panels)
# =============================================================================

def create_bbb_figure(physio_data, patho_data, output_dir):
    """BBB-specific markers: Claudin-5, ICAM-1, CCL2."""
    
    physio_stats = compute_group_stats(physio_data)
    patho_stats = compute_group_stats(patho_data)
    t = list(physio_data.values())[0]['t'].values
    
    fig = plt.figure(figsize=(7.2, 8))
    gs = GridSpec(3, 2, figure=fig, hspace=0.38, wspace=0.35)
    
    panels = [
        ('NFkB', 'NF-κB Activation', 'NF-κB Signaling', gs[0, 0], 'A'),
        ('TRPV4_expr', 'TRPV4 Expression', 'TRPV4 Expression', gs[0, 1], 'B'),
        ('Cldn5', 'Claudin-5', 'Claudin-5 (Tight Junction)', gs[1, 0], 'C'),
        ('ICAM1', 'ICAM-1', 'ICAM-1 (Adhesion)', gs[1, 1], 'D'),  # ADDED
        ('CCL2', 'CCL2/MCP-1', 'CCL2 (Chemokine)', gs[2, 0], 'E'),  # ADDED
        ('TNFa', 'TNF-α (pg/ml)', 'TNF-α Input', gs[2, 1], 'F'),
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
    
    fig.suptitle('TRPV4: BBB Markers & Signaling (Mean ± SEM)', fontsize=11, fontweight='bold', y=0.995)
    
    plt.savefig(output_dir / 'Figure_TRPV4_BBB.png', dpi=300, bbox_inches='tight', facecolor='white')
    plt.savefig(output_dir / 'Figure_TRPV4_BBB.pdf', bbox_inches='tight', facecolor='white')
    plt.close()
    print("✓ Figure_TRPV4_BBB")

# =============================================================================
# FIGURE 3: COMPLETE (12 panels - all variables)
# =============================================================================

def create_complete_figure(physio_data, patho_data, output_dir):
    """ALL 12 variables in one comprehensive figure."""
    
    physio_stats = compute_group_stats(physio_data)
    patho_stats = compute_group_stats(patho_data)
    t = list(physio_data.values())[0]['t'].values
    
    fig = plt.figure(figsize=(10, 12))
    gs = GridSpec(4, 3, figure=fig, hspace=0.4, wspace=0.35)
    
    panels = [
        # Row 1: Channel activity
        ('itrpv4', '$I_{TRPV4}$ (mA/cm²)', 'TRPV4 Current', gs[0, 0], 'A'),
        ('Po', 'Open Probability', 'Channel Gating', gs[0, 1], 'B'),
        ('TRPV4_expr', 'Expression', 'TRPV4 Expression', gs[0, 2], 'C'),
        # Row 2: Ionic currents
        ('ica', '$I_{Ca}$ (mA/cm²)', 'Calcium Current', gs[1, 0], 'D'),
        ('ina', '$I_{Na}$ (mA/cm²)', 'Sodium Current', gs[1, 1], 'E'),
        ('ik', '$I_{K}$ (mA/cm²)', 'Potassium Current', gs[1, 2], 'F'),
        # Row 3: BBB markers
        ('Cldn5', 'Claudin-5', 'Claudin-5 (Tight Junction)', gs[2, 0], 'G'),
        ('ICAM1', 'ICAM-1', 'ICAM-1 (Adhesion)', gs[2, 1], 'H'),
        ('CCL2', 'CCL2/MCP-1', 'CCL2 (Chemokine)', gs[2, 2], 'I'),
        # Row 4: Signaling
        ('NFkB', 'NF-κB', 'NF-κB Signaling', gs[3, 0], 'J'),
        ('TNFa', 'TNF-α (pg/ml)', 'TNF-α Input', gs[3, 1], 'K'),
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
        ax.text(-0.15, 1.05, label, transform=ax.transAxes, fontsize=11, fontweight='bold')
        
        if label == 'A':
            ax.legend(loc='best', fontsize=7)
    
    # Hide empty subplot
    ax_empty = fig.add_subplot(gs[3, 2])
    ax_empty.axis('off')
    
    # Add summary text in empty space
    summary_text = """Key Findings:
• TRPV4 Po saturates at 1.0
• Pathology: ↑ iNa, ↑ iCa, ↑ iK
• ↓ Claudin-5 (tight junction loss)
• ↑ ICAM-1 (leukocyte adhesion)
• ↑ CCL2 (chemotaxis)"""
    ax_empty.text(0.1, 0.5, summary_text, transform=ax_empty.transAxes, 
                  fontsize=8, va='center', family='monospace',
                  bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.3))
    
    fig.suptitle('TRPV4 Complete Analysis: Physiology vs Pathology', 
                 fontsize=12, fontweight='bold', y=0.995)
    
    plt.savefig(output_dir / 'Figure_TRPV4_Complete.png', dpi=300, bbox_inches='tight', facecolor='white')
    plt.savefig(output_dir / 'Figure_TRPV4_Complete.pdf', bbox_inches='tight', facecolor='white')
    plt.close()
    print("✓ Figure_TRPV4_Complete")

# =============================================================================
# MAIN
# =============================================================================

def main():
    print("=" * 60)
    print("TRPV4: Complete Analysis with ALL Variables")
    print("=" * 60)
    
    output_dir = Path(".")
    
    print("\n[1] Loading Physiology datasets...")
    physio_data = load_condition(BASE_PATH, PHYSIOLOGY, "Physiology")
    
    print("\n[2] Loading Pathology datasets...")
    patho_data = load_condition(BASE_PATH, PATHOLOGY, "Pathology")
    
    if not physio_data or not patho_data:
        print("Error loading data!")
        return
    
    print("\n[3] Generating figures...")
    create_currents_figure(physio_data, patho_data, output_dir)
    create_bbb_figure(physio_data, patho_data, output_dir)
    create_complete_figure(physio_data, patho_data, output_dir)
    
    print("\n" + "=" * 60)
    print("Complete!")
    print("=" * 60)

if __name__ == "__main__":
    main()