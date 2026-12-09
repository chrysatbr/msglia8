# -*- coding: utf-8 -*-
"""
Created on Wed Jan  7 21:49:50 2026

@author: tsimp
"""

#!/usr/bin/env python3
"""
Panel D: Charge Accumulation Dynamics (IMPROVED)
================================================
Instead of TRP fraction (which doesn't separate groups),
show Q_TRP and Q_Piezo separately to reveal kinetic differences.

If this still doesn't show meaningful differences, 
recommend moving to supplementary or removing.
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path
from scipy.ndimage import gaussian_filter1d
from scipy.integrate import cumulative_trapezoid
from matplotlib.lines import Line2D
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

def compute_cumulative_charges(data, condition):
    """Compute Q_Piezo(t) and Q_TRP(t) separately."""
    cells = list(data['piezo1'][condition].keys())
    Q_piezo_list, Q_trp_list = [], []
    t_common = None
    
    for cell in cells:
        if cell not in data['piezo1'][condition]:
            continue
        t = data['piezo1'][condition][cell]['t'].values
        if t_common is None:
            t_common = t
        
        i_p1 = np.abs(data['piezo1'][condition][cell]['ipiezo'].values) if cell in data['piezo1'][condition] else np.zeros(len(t))
        i_p2 = np.abs(data['piezo2'][condition][cell]['ipiezo'].values) if cell in data['piezo2'][condition] else np.zeros(len(t))
        i_a1 = np.abs(data['trpa1'][condition][cell]['itrpa1'].values) if cell in data['trpa1'][condition] else np.zeros(len(t))
        i_v4 = np.abs(data['trpv4'][condition][cell]['itrpv4'].values) if cell in data['trpv4'][condition] else np.zeros(len(t))
        
        i_piezo = i_p1 + i_p2
        i_trp = i_a1 + i_v4
        
        Q_piezo = np.concatenate([[0], cumulative_trapezoid(i_piezo, t)])
        Q_trp = np.concatenate([[0], cumulative_trapezoid(i_trp, t)])
        
        Q_piezo_list.append(Q_piezo)
        Q_trp_list.append(Q_trp)
    
    return np.array(Q_piezo_list), np.array(Q_trp_list), t_common

def create_panel_D():
    data = load_all_data()
    
    Q_piezo_p, Q_trp_p, t = compute_cumulative_charges(data, 'physio')
    Q_piezo_t, Q_trp_t, _ = compute_cumulative_charges(data, 'patho')
    
    # Mean and SEM
    def mean_sem(arr):
        return np.mean(arr, axis=0), np.std(arr, axis=0) / np.sqrt(len(arr))
    
    # Normalize by max Q_total_physio to show relative scale
    max_Q = max(Q_trp_p.mean(axis=0).max(), Q_piezo_p.mean(axis=0).max(),
                Q_trp_t.mean(axis=0).max(), Q_piezo_t.mean(axis=0).max())
    
    Q_piezo_p_mean, Q_piezo_p_sem = mean_sem(Q_piezo_p / max_Q)
    Q_trp_p_mean, Q_trp_p_sem = mean_sem(Q_trp_p / max_Q)
    Q_piezo_t_mean, Q_piezo_t_sem = mean_sem(Q_piezo_t / max_Q)
    Q_trp_t_mean, Q_trp_t_sem = mean_sem(Q_trp_t / max_Q)
    
    fig, ax = plt.subplots(figsize=(4.5, 3.5))
    
    lw = 1.8
    alpha_fill = 0.15
    
    # Physiology: solid Piezo, dashed TRP (blue)
    ax.plot(t, Q_piezo_p_mean, color=PHYSIO_COLOR, linewidth=lw, linestyle='-')
    ax.fill_between(t, Q_piezo_p_mean - Q_piezo_p_sem, Q_piezo_p_mean + Q_piezo_p_sem, 
                    color=PHYSIO_COLOR, alpha=alpha_fill)
    ax.plot(t, Q_trp_p_mean, color=PHYSIO_COLOR, linewidth=lw, linestyle='--')
    ax.fill_between(t, Q_trp_p_mean - Q_trp_p_sem, Q_trp_p_mean + Q_trp_p_sem, 
                    color=PHYSIO_COLOR, alpha=alpha_fill*0.7)
    
    # Pathology: solid Piezo, dashed TRP (red)
    ax.plot(t, Q_piezo_t_mean, color=PATHO_COLOR, linewidth=lw, linestyle='-')
    ax.fill_between(t, Q_piezo_t_mean - Q_piezo_t_sem, Q_piezo_t_mean + Q_piezo_t_sem, 
                    color=PATHO_COLOR, alpha=alpha_fill)
    ax.plot(t, Q_trp_t_mean, color=PATHO_COLOR, linewidth=lw, linestyle='--')
    ax.fill_between(t, Q_trp_t_mean - Q_trp_t_sem, Q_trp_t_mean + Q_trp_t_sem, 
                    color=PATHO_COLOR, alpha=alpha_fill*0.7)
    
    ax.set_xlabel('Time (ms)')
    ax.set_ylabel('Normalized Charge (a.u.)')
    ax.set_title('D', loc='left', fontweight='bold', fontsize=14)
    ax.set_xlim(0, 2500)
    ax.set_ylim(0, None)
    
    # Legend
    legend_elements = [
        Line2D([0], [0], color=PHYSIO_COLOR, linewidth=2, label='Physiology'),
        Line2D([0], [0], color=PATHO_COLOR, linewidth=2, label='Pathology'),
        Line2D([0], [0], color='gray', linewidth=1.5, linestyle='-', label='$Q_{Piezo}$'),
        Line2D([0], [0], color='gray', linewidth=1.5, linestyle='--', label='$Q_{TRP}$'),
    ]
    ax.legend(handles=legend_elements, loc='upper left', fontsize=8, frameon=False)
    
    plt.tight_layout()
    
    output_path = Path("Panel_D_Charge_Accumulation.png")
    plt.savefig(output_path, dpi=300, bbox_inches='tight', facecolor='white')
    plt.savefig(output_path.with_suffix('.pdf'), bbox_inches='tight', facecolor='white')
    print(f"✓ Saved: {output_path}")
    
    # Print summary for decision
    print("\n=== Summary for Panel D decision ===")
    print(f"Final Q_TRP/Q_total (Physiology): {Q_trp_p.mean(axis=0)[-1]/(Q_trp_p.mean(axis=0)[-1]+Q_piezo_p.mean(axis=0)[-1]):.3f}")
    print(f"Final Q_TRP/Q_total (Pathology): {Q_trp_t.mean(axis=0)[-1]/(Q_trp_t.mean(axis=0)[-1]+Q_piezo_t.mean(axis=0)[-1]):.3f}")
    print("\nIf these values are nearly identical, consider:")
    print("  - Moving this panel to supplementary")
    print("  - Or removing it from main figure")
    
    plt.close()
    return output_path

if __name__ == "__main__":
    create_panel_D()