# -*- coding: utf-8 -*-
"""
Created on Wed Jan  7 21:51:37 2026

@author: tsimp
"""

#!/usr/bin/env python3
"""
Panel G: Coupling Network (IMPROVED - QUALITATIVE)
==================================================
- No r values on edges (fragile with n=3)
- Show edge only if |r| > 0.8 (threshold)
- Clear labels: Piezo1, Piezo2, TRPA1, TRPV4
- Caption will state: "exploratory, n=3"
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from matplotlib.lines import Line2D
from pathlib import Path
from scipy import stats
import warnings
warnings.filterwarnings('ignore')

BASE_PATH = Path("C:/Users/tsimp/msglia1-main/Results_mech")

DATASETS = {
    'piezo1': {
        'physio': {
            "Ohgomori 100.1": "piezo1/ohgomori 100.1/2500ms (real time 8.79s)/Piezo1_dynamics.txt",
            "Ohgomori 100.6": "piezo1/ohgomori 100.6/2500ms (real time 4s)/Piezo1_dynamics.txt",
            "Ohgomori 15": "piezo1/ohgomori 15/2500ms (real time 1.98s)/Piezo1_dynamics.txt",
        },
        'patho': {
            "Tsirka M23": "piezo1/m23_tsirka/2500ms (real time 0.45s)/Piezo1_dynamics.txt",
            "Tsirka M30": "piezo1/m30_tssirka/2500ms (real 0.27s)/Piezo1_dynamics.txt",
            "Tsirka M32": "piezo1/m32_tsirka/2500ms (real 0.3s)/Piezo1_dynamics.txt",
        },
        'columns': ['t', 'mforce', 'ipiezo', 'v', 'ica', 'ina', 'ik', 'Po', 'scaled_density'],
        'current_col': 'ipiezo',
    },
    'piezo2': {
        'physio': {
            "Ohgomori 100.1": "piezo2/ohgomori 100.1/2500ms (real time 8.79s)/Piezo2_dynamics.txt",
            "Ohgomori 100.6": "piezo2/ohgomori 100.6/2500ms (real time 4s)/Piezo2_dynamics.txt",
            "Ohgomori 15": "piezo2/ohgomori 15/2500ms (real time 1.98s)/Piezo2_dynamics.txt",
        },
        'patho': {
            "Tsirka M23": "piezo2/m23_tsirka/2500ms (real time 0.45s)/Piezo2_dynamics.txt",
            "Tsirka M30": "piezo2/m30_tsirka/2500ms (real 0.27s)/Piezo2_dynamics.txt",
            "Tsirka M32": "piezo2/m32_tsirka/2500ms (real 0.3s)/Piezo2_dynamics.txt",
        },
        'columns': ['t', 'mforce', 'ipiezo', 'v', 'ica', 'ina', 'ik', 'Po', 'scaled_density'],
        'current_col': 'ipiezo',
    },
    'trpa1': {
        'physio': {
            "Ohgomori 100.1": "trpa1/ohgomori 100.1/2500ms (real time 10s)/TRPA1_microglia_dynamics.txt",
            "Ohgomori 100.6": "trpa1/ohgomori 100.6/2500ms (real time 6s)/TRPA1_microglia_dynamics.txt",
            "Ohgomori 15": "trpa1/ohgomori 15/2500ms (real time 3s)/TRPA1_microglia_dynamics.txt",
        },
        'patho': {
            "Tsirka M23": "trpa1/m23_tsirka/2500ms (real time 0.7s)/TRPA1_microglia_dynamics.txt",
            "Tsirka M30": "trpa1/m30_tsirka/2500ms (real time 0.42s)/TRPA1_microglia_dynamics.txt",
            "Tsirka M32": "trpa1/m32_tsirka/2500ms (real time 0.5s)/TRPA1_microglia_dynamics.txt",
        },
        'columns': ['t', 'OxStress', 'Ca_i', 'Po', 'NFkB', 'TNFa', 'IL1b', 'ica', 'ina', 'ik', 'itrpa1'],
        'current_col': 'itrpa1',
    },
    'trpv4': {
        'physio': {
            "Ohgomori 100.1": "trpv4/ohgomori 100.1/2500ms (real time 31s)/TRPV4_microglia_dynamics.txt",
            "Ohgomori 100.6": "trpv4/ohgomori 100.6/2500ms (real time 18.25s)/TRPV4_microglia_dynamics.txt",
            "Ohgomori 15": "trpv4/ohgomori 15/2500ms (real time 9s)/TRPV4_microglia_dynamics.txt",
        },
        'patho': {
            "Tsirka M23": "trpv4/m23_tsirka/2500ms (real time 1.8s)/TRPV4_microglia_dynamics.txt",
            "Tsirka M30": "trpv4/m30_tssirka/2500ms (real time 1s)/TRPV4_microglia_dynamics.txt",
            "Tsirka M32": "trpv4/m32_tsirka/2500ms (real time 1.2s)/TRPV4_microglia_dynamics.txt",
        },
        'columns': ['t', 'TNFa', 'TRPV4_expr', 'Po', 'NFkB', 'Cldn5', 'ICAM1', 'CCL2', 'ica', 'ina', 'ik', 'itrpv4'],
        'current_col': 'itrpv4',
    },
}

PHYSIO_COLOR = '#2166ac'
PATHO_COLOR = '#b2182b'

# Channel colors for nodes
CHANNEL_COLORS = {
    0: '#1b7837',  # Piezo1 - green
    1: '#762a83',  # Piezo2 - purple
    2: '#e41a1c',  # TRPA1 - red
    3: '#377eb8',  # TRPV4 - blue
}

CHANNEL_LABELS = ['Piezo1', 'Piezo2', 'TRPA1', 'TRPV4']

R_THRESHOLD = 0.8  # Only show edges with |r| >= this

plt.rcParams.update({
    'font.family': 'sans-serif',
    'font.size': 9,
    'axes.labelsize': 10,
    'axes.titlesize': 11,
    'axes.linewidth': 0.8,
    'figure.dpi': 300,
})

def load_dataset(filepath, columns, is_trp=False):
    try:
        if is_trp:
            df = pd.read_csv(filepath, sep=r'\s+', comment='#', header=None, names=columns)
        else:
            df = pd.read_csv(filepath, sep='\t', header=None, names=columns)
        return df.apply(pd.to_numeric, errors='coerce')
    except:
        return None

def load_all_data():
    data = {}
    for channel, config in DATASETS.items():
        data[channel] = {'physio': {}, 'patho': {}}
        is_trp = channel in ['trpa1', 'trpv4']
        for name, path in config['physio'].items():
            df = load_dataset(BASE_PATH / path, config['columns'], is_trp)
            if df is not None:
                data[channel]['physio'][name] = df
        for name, path in config['patho'].items():
            df = load_dataset(BASE_PATH / path, config['columns'], is_trp)
            if df is not None:
                data[channel]['patho'][name] = df
    return data

def compute_correlations(data, condition):
    """Compute correlation matrix."""
    channels = ['piezo1', 'piezo2', 'trpa1', 'trpv4']
    metrics = {ch: [] for ch in channels}
    
    cells = list(data['piezo1'][condition].keys())
    for cell in cells:
        for ch in channels:
            if cell in data[ch][condition]:
                current_col = DATASETS[ch]['current_col']
                peak = np.abs(data[ch][condition][cell][current_col].min())
                metrics[ch].append(peak)
            else:
                metrics[ch].append(np.nan)
    
    corr_matrix = np.zeros((4, 4))
    for i, ch1 in enumerate(channels):
        for j, ch2 in enumerate(channels):
            if i == j:
                corr_matrix[i, j] = 1.0
            else:
                valid = ~(np.isnan(metrics[ch1]) | np.isnan(metrics[ch2]))
                if np.sum(valid) >= 2:
                    try:
                        r, _ = stats.pearsonr(
                            np.array(metrics[ch1])[valid],
                            np.array(metrics[ch2])[valid]
                        )
                        corr_matrix[i, j] = r
                    except:
                        corr_matrix[i, j] = 0
    
    return corr_matrix

def draw_network(ax, corr_matrix, title, title_color):
    """Draw network - qualitative, no r values on edges."""
    
    # Diamond layout for 4 nodes
    positions = {
        0: (0, 1.2),     # Piezo1 (top)
        1: (1.2, 0),     # Piezo2 (right)
        2: (0, -1.2),    # TRPA1 (bottom)
        3: (-1.2, 0),    # TRPV4 (left)
    }
    
    # Draw edges first (only if |r| >= threshold)
    for i in range(4):
        for j in range(i+1, 4):
            r = corr_matrix[i, j]
            if not np.isnan(r) and abs(r) >= R_THRESHOLD:
                x = [positions[i][0], positions[j][0]]
                y = [positions[i][1], positions[j][1]]
                
                # Green for positive, red for negative
                color = '#2ca02c' if r > 0 else '#d62728'
                width = 3.0
                
                ax.plot(x, y, color=color, linewidth=width, alpha=0.7, zorder=1, solid_capstyle='round')
    
    # Draw nodes
    node_radius = 0.35
    for i in range(4):
        circle = plt.Circle(positions[i], node_radius, 
                           color=CHANNEL_COLORS[i], alpha=0.9, zorder=2,
                           edgecolor='white', linewidth=2)
        ax.add_patch(circle)
        
        # Label inside node
        ax.text(positions[i][0], positions[i][1], CHANNEL_LABELS[i], 
               fontsize=8, ha='center', va='center', fontweight='bold', 
               color='white', zorder=3)
    
    ax.set_xlim(-2, 2)
    ax.set_ylim(-2, 2)
    ax.set_aspect('equal')
    ax.axis('off')
    ax.set_title(title, fontsize=11, color=title_color, fontweight='bold', pad=15)

def create_panel_G():
    data = load_all_data()
    
    corr_physio = compute_correlations(data, 'physio')
    corr_patho = compute_correlations(data, 'patho')
    
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7, 4))
    
    # Main title
    fig.text(0.02, 0.95, 'G', fontsize=14, fontweight='bold', transform=fig.transFigure)
    
    draw_network(ax1, corr_physio, 'Physiology', PHYSIO_COLOR)
    draw_network(ax2, corr_patho, 'Pathology', PATHO_COLOR)
    
    # Legend
    legend_elements = [
        Line2D([0], [0], color='#2ca02c', linewidth=3, label='Positive coupling'),
        Line2D([0], [0], color='#d62728', linewidth=3, label='Negative coupling'),
    ]
    fig.legend(handles=legend_elements, loc='lower center', ncol=2, fontsize=8, 
              frameon=False, bbox_to_anchor=(0.5, 0.02))
    
    # Note about threshold
    fig.text(0.5, 0.12, f'Edges shown for |r| ≥ {R_THRESHOLD}', 
            fontsize=7, ha='center', style='italic', color='gray')
    
    plt.tight_layout()
    plt.subplots_adjust(bottom=0.18, top=0.88)
    
    output_path = Path("Panel_G_Coupling_Network.png")
    plt.savefig(output_path, dpi=300, bbox_inches='tight', facecolor='white')
    plt.savefig(output_path.with_suffix('.pdf'), bbox_inches='tight', facecolor='white')
    print(f"✓ Saved: {output_path}")
    
    # Print correlation values
    channels = ['Piezo1', 'Piezo2', 'TRPA1', 'TRPV4']
    print("\nCorrelation matrices (for caption/supplement):")
    print("\nPhysiology:")
    for i in range(4):
        for j in range(i+1, 4):
            print(f"  {channels[i]}-{channels[j]}: r = {corr_physio[i,j]:.2f}")
    
    print("\nPathology:")
    for i in range(4):
        for j in range(i+1, 4):
            print(f"  {channels[i]}-{channels[j]}: r = {corr_patho[i,j]:.2f}")
    
    plt.close()
    return output_path

if __name__ == "__main__":
    create_panel_G()