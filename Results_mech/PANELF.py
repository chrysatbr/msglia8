# -*- coding: utf-8 -*-
"""
Created on Wed Jan  7 21:51:14 2026

@author: tsimp
"""

#!/usr/bin/env python3
"""
Panel F: Integrated Response (IMPROVED - SPLIT)
================================================
Split into two subpanels: Piezo AUC and TRP AUC
This avoids scale issues and shows relative changes clearly.
Individual data points shown, no heavy error bar emphasis.
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path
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

plt.rcParams.update({
    'font.family': 'sans-serif',
    'font.size': 9,
    'axes.labelsize': 10,
    'axes.titlesize': 11,
    'axes.linewidth': 0.8,
    'axes.spines.top': False,
    'axes.spines.right': False,
    'xtick.labelsize': 9,
    'ytick.labelsize': 9,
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

def compute_auc(data):
    """Compute AUC for all channels."""
    results = {}
    for channel in ['piezo1', 'piezo2', 'trpa1', 'trpv4']:
        current_col = DATASETS[channel]['current_col']
        results[channel] = {'physio': [], 'patho': []}
        
        for cond in ['physio', 'patho']:
            for cell, df in data[channel][cond].items():
                auc = np.trapz(np.abs(df[current_col].values), df['t'].values)
                results[channel][cond].append(auc)
    
    return results

def create_panel_F():
    data = load_all_data()
    auc_data = compute_auc(data)
    
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(6, 3.5))
    
    width = 0.35
    np.random.seed(42)
    
    # === LEFT: Piezo channels ===
    piezo_channels = ['piezo1', 'piezo2']
    x1 = np.arange(len(piezo_channels))
    
    for i, ch in enumerate(piezo_channels):
        physio_vals = auc_data[ch]['physio']
        patho_vals = auc_data[ch]['patho']
        
        # Bars (mean only, light)
        ax1.bar(x1[i] - width/2, np.mean(physio_vals), width, 
               color=PHYSIO_COLOR, alpha=0.4, edgecolor=PHYSIO_COLOR, linewidth=1)
        ax1.bar(x1[i] + width/2, np.mean(patho_vals), width, 
               color=PATHO_COLOR, alpha=0.4, edgecolor=PATHO_COLOR, linewidth=1)
        
        # Individual points
        jitter_p = np.random.uniform(-0.06, 0.06, len(physio_vals))
        jitter_t = np.random.uniform(-0.06, 0.06, len(patho_vals))
        ax1.scatter(np.full(len(physio_vals), x1[i] - width/2) + jitter_p, physio_vals,
                   c=PHYSIO_COLOR, s=50, alpha=0.9, zorder=5, edgecolors='white', linewidth=0.8)
        ax1.scatter(np.full(len(patho_vals), x1[i] + width/2) + jitter_t, patho_vals,
                   c=PATHO_COLOR, s=50, alpha=0.9, zorder=5, edgecolors='white', linewidth=0.8)
    
    ax1.set_ylabel('AUC (mA·ms/cm²)')
    ax1.set_title('Piezo Channels', fontsize=10, fontweight='bold')
    ax1.set_xticks(x1)
    ax1.set_xticklabels(['Piezo1', 'Piezo2'])
    ax1.set_ylim(0, None)
    
    # === RIGHT: TRP channels ===
    trp_channels = ['trpa1', 'trpv4']
    x2 = np.arange(len(trp_channels))
    
    for i, ch in enumerate(trp_channels):
        physio_vals = auc_data[ch]['physio']
        patho_vals = auc_data[ch]['patho']
        
        ax2.bar(x2[i] - width/2, np.mean(physio_vals), width, 
               color=PHYSIO_COLOR, alpha=0.4, edgecolor=PHYSIO_COLOR, linewidth=1)
        ax2.bar(x2[i] + width/2, np.mean(patho_vals), width, 
               color=PATHO_COLOR, alpha=0.4, edgecolor=PATHO_COLOR, linewidth=1)
        
        jitter_p = np.random.uniform(-0.06, 0.06, len(physio_vals))
        jitter_t = np.random.uniform(-0.06, 0.06, len(patho_vals))
        ax2.scatter(np.full(len(physio_vals), x2[i] - width/2) + jitter_p, physio_vals,
                   c=PHYSIO_COLOR, s=50, alpha=0.9, zorder=5, edgecolors='white', linewidth=0.8)
        ax2.scatter(np.full(len(patho_vals), x2[i] + width/2) + jitter_t, patho_vals,
                   c=PATHO_COLOR, s=50, alpha=0.9, zorder=5, edgecolors='white', linewidth=0.8)
    
    ax2.set_ylabel('AUC (mA·ms/cm²)')
    ax2.set_title('TRP Channels', fontsize=10, fontweight='bold')
    ax2.set_xticks(x2)
    ax2.set_xticklabels(['TRPA1', 'TRPV4'])
    ax2.set_ylim(0, None)
    
    # Legend (once)
    from matplotlib.patches import Patch
    legend_elements = [
        Patch(facecolor=PHYSIO_COLOR, alpha=0.6, label='Physiology'),
        Patch(facecolor=PATHO_COLOR, alpha=0.6, label='Pathology'),
    ]
    ax2.legend(handles=legend_elements, loc='upper right', fontsize=8, frameon=False)
    
    # Main title
    fig.text(0.02, 0.95, 'F', fontsize=14, fontweight='bold', transform=fig.transFigure)
    
    plt.tight_layout()
    plt.subplots_adjust(top=0.88)
    
    output_path = Path("Panel_F_Integrated_Response.png")
    plt.savefig(output_path, dpi=300, bbox_inches='tight', facecolor='white')
    plt.savefig(output_path.with_suffix('.pdf'), bbox_inches='tight', facecolor='white')
    print(f"✓ Saved: {output_path}")
    
    # Print stats
    print("\nAUC Statistics (mA·ms/cm²):")
    for ch in ['piezo1', 'piezo2', 'trpa1', 'trpv4']:
        p_mean = np.mean(auc_data[ch]['physio'])
        t_mean = np.mean(auc_data[ch]['patho'])
        change = (t_mean - p_mean) / p_mean * 100 if p_mean > 0 else 0
        print(f"  {ch.upper()}: Physio={p_mean:.0f}, Patho={t_mean:.0f}, Change={change:+.0f}%")
    
    plt.close()
    return output_path

if __name__ == "__main__":
    create_panel_F()