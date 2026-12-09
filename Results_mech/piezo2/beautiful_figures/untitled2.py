# -*- coding: utf-8 -*-
"""
Created on Wed Jan  7 16:18:06 2026

@author: tsimp
"""

#!/usr/bin/env python3
"""
Piezo1 vs Piezo2: Beautiful Publication Figures
================================================
High-quality traces and phase plots for Nature-level publication.
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from pathlib import Path
from scipy.ndimage import gaussian_filter1d
import matplotlib.patches as mpatches
from matplotlib.lines import Line2D
import warnings
warnings.filterwarnings('ignore')

# =============================================================================
# CONFIGURATION
# =============================================================================

BASE_PATH = Path("C:/Users/tsimp/msglia1-main/Results_mech")

# Datasets
PIEZO1_PHYSIOLOGY = {
    "Ohgomori 100.1": "piezo1/ohgomori 100.1/2500ms (real time 8.79s)/Piezo1_dynamics.txt",
    "Ohgomori 100.6": "piezo1/ohgomori 100.6/2500ms (real time 4s)/Piezo1_dynamics.txt",
    "Ohgomori 15": "piezo1/ohgomori 15/2500ms (real time 1.98s)/Piezo1_dynamics.txt",
}

PIEZO1_PATHOLOGY = {
    "Tsirka M23": "piezo1/m23_tsirka/2500ms (real time 0.45s)/Piezo1_dynamics.txt",
    "Tsirka M30": "piezo1/m30_tssirka/2500ms (real 0.27s)/Piezo1_dynamics.txt",
    "Tsirka M32": "piezo1/m32_tsirka/2500ms (real 0.3s)/Piezo1_dynamics.txt",
}

PIEZO2_PHYSIOLOGY = {
    "Ohgomori 100.1": "piezo2/ohgomori 100.1/2500ms (real time 8.79s)/Piezo2_dynamics.txt",
    "Ohgomori 100.6": "piezo2/ohgomori 100.6/2500ms (real time 4s)/Piezo2_dynamics.txt",
    "Ohgomori 15": "piezo2/ohgomori 15/2500ms (real time 1.98s)/Piezo2_dynamics.txt",
}

PIEZO2_PATHOLOGY = {
    "Tsirka M23": "piezo2/m23_tsirka/2500ms (real time 0.45s)/Piezo2_dynamics.txt",
    "Tsirka M30": "piezo2/m30_tssirka/2500ms (real 0.23s)/Piezo2_dynamics.txt",
    "Tsirka M32": "piezo2/m32_tsirka/2500ms (real 0.3s)/Piezo2_dynamics.txt",
}

COLUMNS = ['t', 'mforce', 'ipiezo', 'v', 'ica', 'ina', 'ik', 'Po', 'scaled_density']

# =============================================================================
# NATURE-STYLE SETTINGS
# =============================================================================

plt.rcParams.update({
    'font.family': 'sans-serif',
    'font.sans-serif': ['Arial', 'Helvetica Neue', 'DejaVu Sans'],
    'font.size': 8,
    'axes.labelsize': 9,
    'axes.titlesize': 10,
    'axes.titleweight': 'bold',
    'axes.linewidth': 0.6,
    'axes.spines.top': False,
    'axes.spines.right': False,
    'xtick.labelsize': 8,
    'ytick.labelsize': 8,
    'xtick.major.width': 0.6,
    'ytick.major.width': 0.6,
    'xtick.major.size': 3,
    'ytick.major.size': 3,
    'legend.fontsize': 7,
    'legend.frameon': False,
    'figure.dpi': 300,
    'savefig.dpi': 300,
    'savefig.bbox': 'tight',
    'savefig.pad_inches': 0.1,
})

# Beautiful color palettes
PIEZO1_COLOR = '#006d77'      # Teal
PIEZO2_COLOR = '#9b2226'      # Deep red

PHYSIO_LIGHT = '#83c5be'      # Light teal
PHYSIO_DARK = '#006d77'       # Dark teal
PATHO_LIGHT = '#e9967a'       # Light salmon
PATHO_DARK = '#9b2226'        # Dark red

# Individual cell colors - Physiology (blues/teals)
PHYSIO_COLORS = ['#264653', '#2a9d8f', '#8ab17d']
# Individual cell colors - Pathology (reds/oranges)  
PATHO_COLORS = ['#9b2226', '#bb3e03', '#ee9b00']

# =============================================================================
# DATA LOADING
# =============================================================================

def load_dataset(filepath):
    try:
        df = pd.read_csv(filepath, sep='\t', header=None, names=COLUMNS)
        df = df.apply(pd.to_numeric, errors='coerce')
        return df
    except:
        return None

def load_all_data(base_path):
    """Load all datasets organized by channel and condition."""
    data = {
        'piezo1_physio': {},
        'piezo1_patho': {},
        'piezo2_physio': {},
        'piezo2_patho': {},
    }
    
    for name, path in PIEZO1_PHYSIOLOGY.items():
        df = load_dataset(base_path / path)
        if df is not None:
            data['piezo1_physio'][name] = df
            
    for name, path in PIEZO1_PATHOLOGY.items():
        df = load_dataset(base_path / path)
        if df is not None:
            data['piezo1_patho'][name] = df
            
    for name, path in PIEZO2_PHYSIOLOGY.items():
        df = load_dataset(base_path / path)
        if df is not None:
            data['piezo2_physio'][name] = df
            
    for name, path in PIEZO2_PATHOLOGY.items():
        df = load_dataset(base_path / path)
        if df is not None:
            data['piezo2_patho'][name] = df
    
    return data

def smooth_data(y, sigma=2):
    """Apply Gaussian smoothing."""
    return gaussian_filter1d(y, sigma=sigma)

def compute_derivative(t, y, smooth=True):
    """Compute derivative with optional smoothing."""
    if smooth:
        y = smooth_data(y, sigma=3)
    dt = np.diff(t)
    dy = np.diff(y)
    return t[:-1], dy/dt

# =============================================================================
# FIGURE 1: Beautiful Current Traces
# =============================================================================

def create_beautiful_traces(data, output_dir):
    """Create publication-quality current traces."""
    
    fig = plt.figure(figsize=(7.2, 6))
    gs = GridSpec(2, 2, figure=fig, hspace=0.35, wspace=0.3)
    
    # =========================================================================
    # Panel A: Piezo1 - Physiology vs Pathology
    # =========================================================================
    ax_a = fig.add_subplot(gs[0, 0])
    
    # Physiology traces
    for i, (name, df) in enumerate(data['piezo1_physio'].items()):
        ax_a.plot(df['t'], df['ipiezo'], color=PHYSIO_COLORS[i], 
                 linewidth=1.2, alpha=0.85)
    
    # Pathology traces  
    for i, (name, df) in enumerate(data['piezo1_patho'].items()):
        ax_a.plot(df['t'], df['ipiezo'], color=PATHO_COLORS[i], 
                 linewidth=1.2, alpha=0.85)
    
    ax_a.set_xlabel('Time (ms)')
    ax_a.set_ylabel('$I_{Piezo1}$ (mA/cm²)')
    ax_a.set_title('Piezo1 Current')
    ax_a.set_xlim(0, 2500)
    ax_a.text(-0.12, 1.05, 'A', transform=ax_a.transAxes, fontsize=12, fontweight='bold')
    
    # =========================================================================
    # Panel B: Piezo2 - Physiology vs Pathology  
    # =========================================================================
    ax_b = fig.add_subplot(gs[0, 1])
    
    for i, (name, df) in enumerate(data['piezo2_physio'].items()):
        ax_b.plot(df['t'], df['ipiezo'], color=PHYSIO_COLORS[i], 
                 linewidth=1.2, alpha=0.85)
    
    for i, (name, df) in enumerate(data['piezo2_patho'].items()):
        ax_b.plot(df['t'], df['ipiezo'], color=PATHO_COLORS[i], 
                 linewidth=1.2, alpha=0.85)
    
    ax_b.set_xlabel('Time (ms)')
    ax_b.set_ylabel('$I_{Piezo2}$ (mA/cm²)')
    ax_b.set_title('Piezo2 Current')
    ax_b.set_xlim(0, 2500)
    ax_b.text(-0.12, 1.05, 'B', transform=ax_b.transAxes, fontsize=12, fontweight='bold')
    
    # =========================================================================
    # Panel C: Voltage traces - Piezo1
    # =========================================================================
    ax_c = fig.add_subplot(gs[1, 0])
    
    for i, (name, df) in enumerate(data['piezo1_physio'].items()):
        ax_c.plot(df['t'], df['v'], color=PHYSIO_COLORS[i], 
                 linewidth=1.2, alpha=0.85)
    
    for i, (name, df) in enumerate(data['piezo1_patho'].items()):
        ax_c.plot(df['t'], df['v'], color=PATHO_COLORS[i], 
                 linewidth=1.2, alpha=0.85)
    
    ax_c.set_xlabel('Time (ms)')
    ax_c.set_ylabel('Membrane Voltage (mV)')
    ax_c.set_title('Piezo1: Voltage Response')
    ax_c.set_xlim(0, 2500)
    ax_c.text(-0.12, 1.05, 'C', transform=ax_c.transAxes, fontsize=12, fontweight='bold')
    
    # =========================================================================
    # Panel D: Voltage traces - Piezo2
    # =========================================================================
    ax_d = fig.add_subplot(gs[1, 1])
    
    for i, (name, df) in enumerate(data['piezo2_physio'].items()):
        ax_d.plot(df['t'], df['v'], color=PHYSIO_COLORS[i], 
                 linewidth=1.2, alpha=0.85)
    
    for i, (name, df) in enumerate(data['piezo2_patho'].items()):
        ax_d.plot(df['t'], df['v'], color=PATHO_COLORS[i], 
                 linewidth=1.2, alpha=0.85)
    
    ax_d.set_xlabel('Time (ms)')
    ax_d.set_ylabel('Membrane Voltage (mV)')
    ax_d.set_title('Piezo2: Voltage Response')
    ax_d.set_xlim(0, 2500)
    ax_d.text(-0.12, 1.05, 'D', transform=ax_d.transAxes, fontsize=12, fontweight='bold')
    
    # Unified legend
    legend_elements = [
        mpatches.Patch(facecolor=PHYSIO_DARK, alpha=0.8, label='Physiology (Ohgomori)'),
        mpatches.Patch(facecolor=PATHO_DARK, alpha=0.8, label='Pathology (Tsirka)')
    ]
    fig.legend(handles=legend_elements, loc='upper center', 
              bbox_to_anchor=(0.5, 1.02), ncol=2, frameon=False, fontsize=9)
    
    save_path = output_dir / 'Figure_Beautiful_Traces.png'
    plt.savefig(save_path, dpi=300, bbox_inches='tight', facecolor='white')
    plt.savefig(output_dir / 'Figure_Beautiful_Traces.pdf', bbox_inches='tight')
    plt.close()
    
    print(f"✓ Saved: {save_path.name}")

# =============================================================================
# FIGURE 2: Beautiful Phase Plots
# =============================================================================

def create_beautiful_phase_plots(data, output_dir):
    """Create publication-quality phase plots."""
    
    fig = plt.figure(figsize=(7.2, 6))
    gs = GridSpec(2, 2, figure=fig, hspace=0.4, wspace=0.35)
    
    # =========================================================================
    # Panel A: Piezo1 Phase Plot
    # =========================================================================
    ax_a = fig.add_subplot(gs[0, 0])
    
    # Physiology
    for i, (name, df) in enumerate(data['piezo1_physio'].items()):
        t, dvdt = compute_derivative(df['t'].values, df['v'].values, smooth=True)
        v = smooth_data(df['v'].values[:-1], sigma=3)
        ax_a.plot(v, dvdt, color=PHYSIO_COLORS[i], linewidth=1.5, alpha=0.8)
    
    # Pathology
    for i, (name, df) in enumerate(data['piezo1_patho'].items()):
        t, dvdt = compute_derivative(df['t'].values, df['v'].values, smooth=True)
        v = smooth_data(df['v'].values[:-1], sigma=3)
        ax_a.plot(v, dvdt, color=PATHO_COLORS[i], linewidth=1.5, alpha=0.8)
    
    ax_a.axhline(y=0, color='#cccccc', linestyle='-', linewidth=0.5, zorder=0)
    ax_a.set_xlabel('Membrane Voltage (mV)')
    ax_a.set_ylabel('dV/dt (mV/ms)')
    ax_a.set_title('Piezo1: Phase Portrait')
    ax_a.text(-0.12, 1.05, 'A', transform=ax_a.transAxes, fontsize=12, fontweight='bold')
    
    # =========================================================================
    # Panel B: Piezo2 Phase Plot
    # =========================================================================
    ax_b = fig.add_subplot(gs[0, 1])
    
    for i, (name, df) in enumerate(data['piezo2_physio'].items()):
        t, dvdt = compute_derivative(df['t'].values, df['v'].values, smooth=True)
        v = smooth_data(df['v'].values[:-1], sigma=3)
        ax_b.plot(v, dvdt, color=PHYSIO_COLORS[i], linewidth=1.5, alpha=0.8)
    
    for i, (name, df) in enumerate(data['piezo2_patho'].items()):
        t, dvdt = compute_derivative(df['t'].values, df['v'].values, smooth=True)
        v = smooth_data(df['v'].values[:-1], sigma=3)
        ax_b.plot(v, dvdt, color=PATHO_COLORS[i], linewidth=1.5, alpha=0.8)
    
    ax_b.axhline(y=0, color='#cccccc', linestyle='-', linewidth=0.5, zorder=0)
    ax_b.set_xlabel('Membrane Voltage (mV)')
    ax_b.set_ylabel('dV/dt (mV/ms)')
    ax_b.set_title('Piezo2: Phase Portrait')
    ax_b.text(-0.12, 1.05, 'B', transform=ax_b.transAxes, fontsize=12, fontweight='bold')
    
    # =========================================================================
    # Panel C: Piezo1 vs Piezo2 - Physiology only
    # =========================================================================
    ax_c = fig.add_subplot(gs[1, 0])
    
    # Plot mean with individual traces faded
    for i, (name, df) in enumerate(data['piezo1_physio'].items()):
        t, dvdt = compute_derivative(df['t'].values, df['v'].values, smooth=True)
        v = smooth_data(df['v'].values[:-1], sigma=3)
        label = 'Piezo1' if i == 0 else ''
        ax_c.plot(v, dvdt, color=PIEZO1_COLOR, linewidth=1.5, alpha=0.7, label=label)
    
    for i, (name, df) in enumerate(data['piezo2_physio'].items()):
        t, dvdt = compute_derivative(df['t'].values, df['v'].values, smooth=True)
        v = smooth_data(df['v'].values[:-1], sigma=3)
        label = 'Piezo2' if i == 0 else ''
        ax_c.plot(v, dvdt, color=PIEZO2_COLOR, linewidth=1.5, alpha=0.7, label=label)
    
    ax_c.axhline(y=0, color='#cccccc', linestyle='-', linewidth=0.5, zorder=0)
    ax_c.set_xlabel('Membrane Voltage (mV)')
    ax_c.set_ylabel('dV/dt (mV/ms)')
    ax_c.set_title('Physiology: Piezo1 vs Piezo2')
    ax_c.legend(loc='upper right', fontsize=8)
    ax_c.text(-0.12, 1.05, 'C', transform=ax_c.transAxes, fontsize=12, fontweight='bold')
    
    # =========================================================================
    # Panel D: Piezo1 vs Piezo2 - Pathology only
    # =========================================================================
    ax_d = fig.add_subplot(gs[1, 1])
    
    for i, (name, df) in enumerate(data['piezo1_patho'].items()):
        t, dvdt = compute_derivative(df['t'].values, df['v'].values, smooth=True)
        v = smooth_data(df['v'].values[:-1], sigma=3)
        label = 'Piezo1' if i == 0 else ''
        ax_d.plot(v, dvdt, color=PIEZO1_COLOR, linewidth=1.5, alpha=0.7, label=label)
    
    for i, (name, df) in enumerate(data['piezo2_patho'].items()):
        t, dvdt = compute_derivative(df['t'].values, df['v'].values, smooth=True)
        v = smooth_data(df['v'].values[:-1], sigma=3)
        label = 'Piezo2' if i == 0 else ''
        ax_d.plot(v, dvdt, color=PIEZO2_COLOR, linewidth=1.5, alpha=0.7, label=label)
    
    ax_d.axhline(y=0, color='#cccccc', linestyle='-', linewidth=0.5, zorder=0)
    ax_d.set_xlabel('Membrane Voltage (mV)')
    ax_d.set_ylabel('dV/dt (mV/ms)')
    ax_d.set_title('Pathology: Piezo1 vs Piezo2')
    ax_d.legend(loc='upper right', fontsize=8)
    ax_d.text(-0.12, 1.05, 'D', transform=ax_d.transAxes, fontsize=12, fontweight='bold')
    
    # Unified legend at top
    legend_elements = [
        mpatches.Patch(facecolor=PHYSIO_DARK, alpha=0.8, label='Physiology'),
        mpatches.Patch(facecolor=PATHO_DARK, alpha=0.8, label='Pathology')
    ]
    fig.legend(handles=legend_elements, loc='upper center', 
              bbox_to_anchor=(0.5, 1.02), ncol=2, frameon=False, fontsize=9)
    
    save_path = output_dir / 'Figure_Beautiful_Phase_Plots.png'
    plt.savefig(save_path, dpi=300, bbox_inches='tight', facecolor='white')
    plt.savefig(output_dir / 'Figure_Beautiful_Phase_Plots.pdf', bbox_inches='tight')
    plt.close()
    
    print(f"✓ Saved: {save_path.name}")

# =============================================================================
# FIGURE 3: Comprehensive Overview Figure
# =============================================================================

def create_comprehensive_figure(data, output_dir):
    """Create a comprehensive 6-panel overview figure."""
    
    fig = plt.figure(figsize=(7.2, 8))
    gs = GridSpec(3, 2, figure=fig, hspace=0.4, wspace=0.35)
    
    # =========================================================================
    # Panel A: Piezo1 Current - All cells
    # =========================================================================
    ax_a = fig.add_subplot(gs[0, 0])
    
    for i, (name, df) in enumerate(data['piezo1_physio'].items()):
        ax_a.plot(df['t'], df['ipiezo'], color=PHYSIO_COLORS[i], 
                 linewidth=1.3, alpha=0.85, linestyle='-')
    for i, (name, df) in enumerate(data['piezo1_patho'].items()):
        ax_a.plot(df['t'], df['ipiezo'], color=PATHO_COLORS[i], 
                 linewidth=1.3, alpha=0.85, linestyle='-')
    
    ax_a.set_xlabel('Time (ms)')
    ax_a.set_ylabel('$I_{Piezo1}$ (mA/cm²)')
    ax_a.set_title('Piezo1 Current Dynamics')
    ax_a.set_xlim(0, 2500)
    ax_a.text(-0.15, 1.05, 'A', transform=ax_a.transAxes, fontsize=12, fontweight='bold')
    
    # =========================================================================
    # Panel B: Piezo2 Current - All cells
    # =========================================================================
    ax_b = fig.add_subplot(gs[0, 1])
    
    for i, (name, df) in enumerate(data['piezo2_physio'].items()):
        ax_b.plot(df['t'], df['ipiezo'], color=PHYSIO_COLORS[i], 
                 linewidth=1.3, alpha=0.85, linestyle='-')
    for i, (name, df) in enumerate(data['piezo2_patho'].items()):
        ax_b.plot(df['t'], df['ipiezo'], color=PATHO_COLORS[i], 
                 linewidth=1.3, alpha=0.85, linestyle='-')
    
    ax_b.set_xlabel('Time (ms)')
    ax_b.set_ylabel('$I_{Piezo2}$ (mA/cm²)')
    ax_b.set_title('Piezo2 Current Dynamics')
    ax_b.set_xlim(0, 2500)
    ax_b.text(-0.15, 1.05, 'B', transform=ax_b.transAxes, fontsize=12, fontweight='bold')
    
    # =========================================================================
    # Panel C: Piezo1 Phase Plot
    # =========================================================================
    ax_c = fig.add_subplot(gs[1, 0])
    
    for i, (name, df) in enumerate(data['piezo1_physio'].items()):
        t, dvdt = compute_derivative(df['t'].values, df['v'].values, smooth=True)
        v = smooth_data(df['v'].values[:-1], sigma=3)
        ax_c.plot(v, dvdt, color=PHYSIO_COLORS[i], linewidth=1.5, alpha=0.8)
    
    for i, (name, df) in enumerate(data['piezo1_patho'].items()):
        t, dvdt = compute_derivative(df['t'].values, df['v'].values, smooth=True)
        v = smooth_data(df['v'].values[:-1], sigma=3)
        ax_c.plot(v, dvdt, color=PATHO_COLORS[i], linewidth=1.5, alpha=0.8)
    
    ax_c.axhline(y=0, color='#cccccc', linestyle='-', linewidth=0.5, zorder=0)
    ax_c.set_xlabel('Membrane Voltage (mV)')
    ax_c.set_ylabel('dV/dt (mV/ms)')
    ax_c.set_title('Piezo1: Phase Portrait')
    ax_c.text(-0.15, 1.05, 'C', transform=ax_c.transAxes, fontsize=12, fontweight='bold')
    
    # =========================================================================
    # Panel D: Piezo2 Phase Plot
    # =========================================================================
    ax_d = fig.add_subplot(gs[1, 1])
    
    for i, (name, df) in enumerate(data['piezo2_physio'].items()):
        t, dvdt = compute_derivative(df['t'].values, df['v'].values, smooth=True)
        v = smooth_data(df['v'].values[:-1], sigma=3)
        ax_d.plot(v, dvdt, color=PHYSIO_COLORS[i], linewidth=1.5, alpha=0.8)
    
    for i, (name, df) in enumerate(data['piezo2_patho'].items()):
        t, dvdt = compute_derivative(df['t'].values, df['v'].values, smooth=True)
        v = smooth_data(df['v'].values[:-1], sigma=3)
        ax_d.plot(v, dvdt, color=PATHO_COLORS[i], linewidth=1.5, alpha=0.8)
    
    ax_d.axhline(y=0, color='#cccccc', linestyle='-', linewidth=0.5, zorder=0)
    ax_d.set_xlabel('Membrane Voltage (mV)')
    ax_d.set_ylabel('dV/dt (mV/ms)')
    ax_d.set_title('Piezo2: Phase Portrait')
    ax_d.text(-0.15, 1.05, 'D', transform=ax_d.transAxes, fontsize=12, fontweight='bold')
    
    # =========================================================================
    # Panel E: Open Probability - Piezo1
    # =========================================================================
    ax_e = fig.add_subplot(gs[2, 0])
    
    for i, (name, df) in enumerate(data['piezo1_physio'].items()):
        ax_e.plot(df['t'], df['Po'], color=PHYSIO_COLORS[i], 
                 linewidth=1.3, alpha=0.85)
    for i, (name, df) in enumerate(data['piezo1_patho'].items()):
        ax_e.plot(df['t'], df['Po'], color=PATHO_COLORS[i], 
                 linewidth=1.3, alpha=0.85)
    
    ax_e.set_xlabel('Time (ms)')
    ax_e.set_ylabel('Open Probability ($P_o$)')
    ax_e.set_title('Piezo1: Channel Gating')
    ax_e.set_xlim(0, 2500)
    ax_e.set_ylim(0, 1)
    ax_e.text(-0.15, 1.05, 'E', transform=ax_e.transAxes, fontsize=12, fontweight='bold')
    
    # =========================================================================
    # Panel F: Open Probability - Piezo2
    # =========================================================================
    ax_f = fig.add_subplot(gs[2, 1])
    
    for i, (name, df) in enumerate(data['piezo2_physio'].items()):
        ax_f.plot(df['t'], df['Po'], color=PHYSIO_COLORS[i], 
                 linewidth=1.3, alpha=0.85)
    for i, (name, df) in enumerate(data['piezo2_patho'].items()):
        ax_f.plot(df['t'], df['Po'], color=PATHO_COLORS[i], 
                 linewidth=1.3, alpha=0.85)
    
    ax_f.set_xlabel('Time (ms)')
    ax_f.set_ylabel('Open Probability ($P_o$)')
    ax_f.set_title('Piezo2: Channel Gating')
    ax_f.set_xlim(0, 2500)
    ax_f.set_ylim(0, 1)
    ax_f.text(-0.15, 1.05, 'F', transform=ax_f.transAxes, fontsize=12, fontweight='bold')
    
    # Create custom legend
    legend_elements = [
        Line2D([0], [0], color=PHYSIO_COLORS[0], linewidth=2, label='Ohgomori 100.1'),
        Line2D([0], [0], color=PHYSIO_COLORS[1], linewidth=2, label='Ohgomori 100.6'),
        Line2D([0], [0], color=PHYSIO_COLORS[2], linewidth=2, label='Ohgomori 15'),
        Line2D([0], [0], color=PATHO_COLORS[0], linewidth=2, label='Tsirka M23'),
        Line2D([0], [0], color=PATHO_COLORS[1], linewidth=2, label='Tsirka M30'),
        Line2D([0], [0], color=PATHO_COLORS[2], linewidth=2, label='Tsirka M32'),
    ]
    
    fig.legend(handles=legend_elements, loc='upper center', 
              bbox_to_anchor=(0.5, 1.02), ncol=6, frameon=False, fontsize=7,
              columnspacing=1)
    
    save_path = output_dir / 'Figure_Comprehensive_Overview.png'
    plt.savefig(save_path, dpi=300, bbox_inches='tight', facecolor='white')
    plt.savefig(output_dir / 'Figure_Comprehensive_Overview.pdf', bbox_inches='tight')
    plt.close()
    
    print(f"✓ Saved: {save_path.name}")

# =============================================================================
# FIGURE 4: Direct Piezo1 vs Piezo2 Comparison (Same Cell)
# =============================================================================

def create_matched_comparison(data, output_dir):
    """Create side-by-side Piezo1 vs Piezo2 for matched cells."""
    
    fig = plt.figure(figsize=(7.2, 7))
    gs = GridSpec(3, 2, figure=fig, hspace=0.4, wspace=0.35)
    
    # Get matched cell names
    physio_names = list(data['piezo1_physio'].keys())
    patho_names = list(data['piezo1_patho'].keys())
    
    # =========================================================================
    # Panel A: Physiology - iPiezo traces
    # =========================================================================
    ax_a = fig.add_subplot(gs[0, 0])
    
    for i, name in enumerate(physio_names):
        if name in data['piezo1_physio'] and name in data['piezo2_physio']:
            df1 = data['piezo1_physio'][name]
            df2 = data['piezo2_physio'][name]
            ax_a.plot(df1['t'], df1['ipiezo'], color=PIEZO1_COLOR, 
                     linewidth=1.2, alpha=0.7)
            ax_a.plot(df2['t'], df2['ipiezo'], color=PIEZO2_COLOR, 
                     linewidth=1.2, alpha=0.7)
    
    ax_a.set_xlabel('Time (ms)')
    ax_a.set_ylabel('$I_{Piezo}$ (mA/cm²)')
    ax_a.set_title('Physiology: Current Traces')
    ax_a.set_xlim(0, 2500)
    ax_a.text(-0.15, 1.05, 'A', transform=ax_a.transAxes, fontsize=12, fontweight='bold')
    
    # Legend for A
    legend_a = [
        Line2D([0], [0], color=PIEZO1_COLOR, linewidth=2, label='Piezo1'),
        Line2D([0], [0], color=PIEZO2_COLOR, linewidth=2, label='Piezo2'),
    ]
    ax_a.legend(handles=legend_a, loc='lower right', fontsize=7)
    
    # =========================================================================
    # Panel B: Pathology - iPiezo traces
    # =========================================================================
    ax_b = fig.add_subplot(gs[0, 1])
    
    for i, name in enumerate(patho_names):
        if name in data['piezo1_patho'] and name in data['piezo2_patho']:
            df1 = data['piezo1_patho'][name]
            df2 = data['piezo2_patho'][name]
            ax_b.plot(df1['t'], df1['ipiezo'], color=PIEZO1_COLOR, 
                     linewidth=1.2, alpha=0.7)
            ax_b.plot(df2['t'], df2['ipiezo'], color=PIEZO2_COLOR, 
                     linewidth=1.2, alpha=0.7)
    
    ax_b.set_xlabel('Time (ms)')
    ax_b.set_ylabel('$I_{Piezo}$ (mA/cm²)')
    ax_b.set_title('Pathology: Current Traces')
    ax_b.set_xlim(0, 2500)
    ax_b.text(-0.15, 1.05, 'B', transform=ax_b.transAxes, fontsize=12, fontweight='bold')
    ax_b.legend(handles=legend_a, loc='lower right', fontsize=7)
    
    # =========================================================================
    # Panel C: Physiology - Phase plot comparison
    # =========================================================================
    ax_c = fig.add_subplot(gs[1, 0])
    
    for name in physio_names:
        if name in data['piezo1_physio'] and name in data['piezo2_physio']:
            df1 = data['piezo1_physio'][name]
            df2 = data['piezo2_physio'][name]
            
            t1, dvdt1 = compute_derivative(df1['t'].values, df1['v'].values, smooth=True)
            v1 = smooth_data(df1['v'].values[:-1], sigma=3)
            ax_c.plot(v1, dvdt1, color=PIEZO1_COLOR, linewidth=1.3, alpha=0.7)
            
            t2, dvdt2 = compute_derivative(df2['t'].values, df2['v'].values, smooth=True)
            v2 = smooth_data(df2['v'].values[:-1], sigma=3)
            ax_c.plot(v2, dvdt2, color=PIEZO2_COLOR, linewidth=1.3, alpha=0.7)
    
    ax_c.axhline(y=0, color='#cccccc', linestyle='-', linewidth=0.5, zorder=0)
    ax_c.set_xlabel('Membrane Voltage (mV)')
    ax_c.set_ylabel('dV/dt (mV/ms)')
    ax_c.set_title('Physiology: Phase Portrait')
    ax_c.text(-0.15, 1.05, 'C', transform=ax_c.transAxes, fontsize=12, fontweight='bold')
    
    # =========================================================================
    # Panel D: Pathology - Phase plot comparison
    # =========================================================================
    ax_d = fig.add_subplot(gs[1, 1])
    
    for name in patho_names:
        if name in data['piezo1_patho'] and name in data['piezo2_patho']:
            df1 = data['piezo1_patho'][name]
            df2 = data['piezo2_patho'][name]
            
            t1, dvdt1 = compute_derivative(df1['t'].values, df1['v'].values, smooth=True)
            v1 = smooth_data(df1['v'].values[:-1], sigma=3)
            ax_d.plot(v1, dvdt1, color=PIEZO1_COLOR, linewidth=1.3, alpha=0.7)
            
            t2, dvdt2 = compute_derivative(df2['t'].values, df2['v'].values, smooth=True)
            v2 = smooth_data(df2['v'].values[:-1], sigma=3)
            ax_d.plot(v2, dvdt2, color=PIEZO2_COLOR, linewidth=1.3, alpha=0.7)
    
    ax_d.axhline(y=0, color='#cccccc', linestyle='-', linewidth=0.5, zorder=0)
    ax_d.set_xlabel('Membrane Voltage (mV)')
    ax_d.set_ylabel('dV/dt (mV/ms)')
    ax_d.set_title('Pathology: Phase Portrait')
    ax_d.text(-0.15, 1.05, 'D', transform=ax_d.transAxes, fontsize=12, fontweight='bold')
    
    # =========================================================================
    # Panel E: Po comparison - Physiology
    # =========================================================================
    ax_e = fig.add_subplot(gs[2, 0])
    
    for name in physio_names:
        if name in data['piezo1_physio'] and name in data['piezo2_physio']:
            df1 = data['piezo1_physio'][name]
            df2 = data['piezo2_physio'][name]
            ax_e.plot(df1['t'], df1['Po'], color=PIEZO1_COLOR, linewidth=1.2, alpha=0.7)
            ax_e.plot(df2['t'], df2['Po'], color=PIEZO2_COLOR, linewidth=1.2, alpha=0.7)
    
    ax_e.set_xlabel('Time (ms)')
    ax_e.set_ylabel('Open Probability ($P_o$)')
    ax_e.set_title('Physiology: Channel Gating')
    ax_e.set_xlim(0, 2500)
    ax_e.set_ylim(0, 1.05)
    ax_e.text(-0.15, 1.05, 'E', transform=ax_e.transAxes, fontsize=12, fontweight='bold')
    
    # =========================================================================
    # Panel F: Po comparison - Pathology
    # =========================================================================
    ax_f = fig.add_subplot(gs[2, 1])
    
    for name in patho_names:
        if name in data['piezo1_patho'] and name in data['piezo2_patho']:
            df1 = data['piezo1_patho'][name]
            df2 = data['piezo2_patho'][name]
            ax_f.plot(df1['t'], df1['Po'], color=PIEZO1_COLOR, linewidth=1.2, alpha=0.7)
            ax_f.plot(df2['t'], df2['Po'], color=PIEZO2_COLOR, linewidth=1.2, alpha=0.7)
    
    ax_f.set_xlabel('Time (ms)')
    ax_f.set_ylabel('Open Probability ($P_o$)')
    ax_f.set_title('Pathology: Channel Gating')
    ax_f.set_xlim(0, 2500)
    ax_f.set_ylim(0, 1.05)
    ax_f.text(-0.15, 1.05, 'F', transform=ax_f.transAxes, fontsize=12, fontweight='bold')
    
    # Main legend
    main_legend = [
        Line2D([0], [0], color=PIEZO1_COLOR, linewidth=2.5, label='Piezo1'),
        Line2D([0], [0], color=PIEZO2_COLOR, linewidth=2.5, label='Piezo2'),
    ]
    fig.legend(handles=main_legend, loc='upper center', 
              bbox_to_anchor=(0.5, 1.01), ncol=2, frameon=False, fontsize=9)
    
    save_path = output_dir / 'Figure_Matched_Comparison.png'
    plt.savefig(save_path, dpi=300, bbox_inches='tight', facecolor='white')
    plt.savefig(output_dir / 'Figure_Matched_Comparison.pdf', bbox_inches='tight')
    plt.close()
    
    print(f"✓ Saved: {save_path.name}")

# =============================================================================
# MAIN
# =============================================================================

def main():
    print("=" * 60)
    print("Creating Beautiful Publication Figures")
    print("=" * 60)
    
    output_dir = Path("beautiful_figures")
    output_dir.mkdir(exist_ok=True)
    
    # Load data
    print("\n[1] Loading data...")
    data = load_all_data(BASE_PATH)
    print(f"    Piezo1 Physiology: {len(data['piezo1_physio'])} cells")
    print(f"    Piezo1 Pathology: {len(data['piezo1_patho'])} cells")
    print(f"    Piezo2 Physiology: {len(data['piezo2_physio'])} cells")
    print(f"    Piezo2 Pathology: {len(data['piezo2_patho'])} cells")
    
    # Generate figures
    print("\n[2] Creating beautiful traces...")
    create_beautiful_traces(data, output_dir)
    
    print("\n[3] Creating beautiful phase plots...")
    create_beautiful_phase_plots(data, output_dir)
    
    print("\n[4] Creating comprehensive overview...")
    create_comprehensive_figure(data, output_dir)
    
    print("\n[5] Creating matched comparison...")
    create_matched_comparison(data, output_dir)
    
    print("\n" + "=" * 60)
    print(f"Complete! Files saved in: {output_dir}/")
    print("=" * 60)

if __name__ == "__main__":
    main()