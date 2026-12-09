# -*- coding: utf-8 -*-
"""
Created on Wed Jan  7 21:49:19 2026

@author: tsimp
"""

#!/usr/bin/env python3
"""
Panel C: Channel Family Currents (IMPROVED)
===========================================
Color = condition (blue physio, red patho)
Line-style = family (solid Piezo, dashed TRP)
y-label: |I| (mA/cm²) not ||I||
Clean single legend
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path
from scipy.ndimage import gaussian_filter1d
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

def compute_family_currents(data, condition):
    cells = list(data['piezo1'][condition].keys())
    piezo_currents, trp_currents = [], []
    t_common = None
    
    for cell in cells:
        if t_common is None and cell in data['piezo1'][condition]:
            t_common = data['piezo1'][condition][cell]['t'].values
        
        i_p1 = np.abs(data['piezo1'][condition][cell]['ipiezo'].values) if cell in data['piezo1'][condition] else np.zeros(len(t_common))
        i_p2 = np.abs(data['piezo2'][condition][cell]['ipiezo'].values) if cell in data['piezo2'][condition] else np.zeros(len(t_common))
        i_a1 = np.abs(data['trpa1'][condition][cell]['itrpa1'].values) if cell in data['trpa1'][condition] else np.zeros(len(t_common))
        i_v4 = np.abs(data['trpv4'][condition][cell]['itrpv4'].values) if cell in data['trpv4'][condition] else np.zeros(len(t_common))
        
        piezo_currents.append(i_p1 + i_p2)
        trp_currents.append(i_a1 + i_v4)
    
    return np.array(piezo_currents), np.array(trp_currents), t_common

def create_panel_C():
    data = load_all_data()
    
    piezo_physio, trp_physio, t = compute_family_currents(data, 'physio')
    piezo_patho, trp_patho, _ = compute_family_currents(data, 'patho')
    
    # Mean and SEM
    def mean_sem(arr):
        return np.mean(arr, axis=0), np.std(arr, axis=0) / np.sqrt(len(arr))
    
    piezo_p_mean, piezo_p_sem = mean_sem(piezo_physio)
    trp_p_mean, trp_p_sem = mean_sem(trp_physio)
    piezo_t_mean, piezo_t_sem = mean_sem(piezo_patho)
    trp_t_mean, trp_t_sem = mean_sem(trp_patho)
    
    # Smooth
    sigma = 3
    piezo_p_mean = gaussian_filter1d(piezo_p_mean, sigma)
    trp_p_mean = gaussian_filter1d(trp_p_mean, sigma)
    piezo_t_mean = gaussian_filter1d(piezo_t_mean, sigma)
    trp_t_mean = gaussian_filter1d(trp_t_mean, sigma)
    
    fig, ax = plt.subplots(figsize=(4.5, 3.5))
    
    # Consistent line width and alpha
    lw = 1.8
    alpha_fill = 0.15
    
    # PHYSIOLOGY (blue)
    ax.plot(t, piezo_p_mean, color=PHYSIO_COLOR, linewidth=lw, linestyle='-')  # Piezo solid
    ax.fill_between(t, piezo_p_mean - piezo_p_sem, piezo_p_mean + piezo_p_sem, 
                    color=PHYSIO_COLOR, alpha=alpha_fill)
    ax.plot(t, trp_p_mean, color=PHYSIO_COLOR, linewidth=lw, linestyle='--')  # TRP dashed
    ax.fill_between(t, trp_p_mean - trp_p_sem, trp_p_mean + trp_p_sem, 
                    color=PHYSIO_COLOR, alpha=alpha_fill*0.7)
    
    # PATHOLOGY (red)
    ax.plot(t, piezo_t_mean, color=PATHO_COLOR, linewidth=lw, linestyle='-')  # Piezo solid
    ax.fill_between(t, piezo_t_mean - piezo_t_sem, piezo_t_mean + piezo_t_sem, 
                    color=PATHO_COLOR, alpha=alpha_fill)
    ax.plot(t, trp_t_mean, color=PATHO_COLOR, linewidth=lw, linestyle='--')  # TRP dashed
    ax.fill_between(t, trp_t_mean - trp_t_sem, trp_t_mean + trp_t_sem, 
                    color=PATHO_COLOR, alpha=alpha_fill*0.7)
    
    ax.set_xlabel('Time (ms)')
    ax.set_ylabel(r'$|I|$ (mA/cm²)')  # Clean notation
    ax.set_title('C', loc='left', fontweight='bold', fontsize=14)
    ax.set_xlim(0, 2500)
    
    # Clean unified legend
    legend_elements = [
        Line2D([0], [0], color=PHYSIO_COLOR, linewidth=2, label='Physiology'),
        Line2D([0], [0], color=PATHO_COLOR, linewidth=2, label='Pathology'),
        Line2D([0], [0], color='gray', linewidth=1.5, linestyle='-', label='Piezo sum'),
        Line2D([0], [0], color='gray', linewidth=1.5, linestyle='--', label='TRP sum'),
    ]
    ax.legend(handles=legend_elements, loc='upper right', fontsize=8, frameon=False)
    
    plt.tight_layout()
    
    output_path = Path("Panel_C_Family_Currents.png")
    plt.savefig(output_path, dpi=300, bbox_inches='tight', facecolor='white')
    plt.savefig(output_path.with_suffix('.pdf'), bbox_inches='tight', facecolor='white')
    print(f"✓ Saved: {output_path}")
    plt.close()
    return output_path

if __name__ == "__main__":
    create_panel_C()