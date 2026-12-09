# -*- coding: utf-8 -*-
"""
Created on Wed Jan  7 21:50:42 2026

@author: tsimp
"""

#!/usr/bin/env python3
"""
Panel E: Kinetics Fingerprint (IMPROVED)
========================================
- Clear channel labels: Piezo1, Piezo2, TRPA1, TRPV4
- Shape = channel, Color = condition
- No "n=3/group" inside (goes to caption)
- Clean x-axis: "Time to peak |I| (ms)"
- Clean log scale tick labels
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path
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

# Clear markers for each channel
CHANNEL_MARKERS = {
    'piezo1': 'o',   # circle
    'piezo2': 's',   # square
    'trpa1': '^',    # triangle
    'trpv4': 'D',    # diamond
}

CHANNEL_LABELS = {
    'piezo1': 'Piezo1',
    'piezo2': 'Piezo2',
    'trpa1': 'TRPA1',
    'trpv4': 'TRPV4',
}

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

def create_panel_E():
    data = load_all_data()
    
    fig, ax = plt.subplots(figsize=(4.5, 4))
    
    channels = ['piezo1', 'piezo2', 'trpa1', 'trpv4']
    
    for channel in channels:
        current_col = DATASETS[channel]['current_col']
        marker = CHANNEL_MARKERS[channel]
        
        for cond, color in [('physio', PHYSIO_COLOR), ('patho', PATHO_COLOR)]:
            ttp_list, peak_list = [], []
            
            for cell, df in data[channel][cond].items():
                current = df[current_col].values
                t = df['t'].values
                
                abs_current = np.abs(current)
                peak_idx = np.argmax(abs_current)
                ttp = max(t[peak_idx], 1)  # Avoid log(0)
                peak = max(abs_current[peak_idx], 0.01)
                
                ttp_list.append(ttp)
                peak_list.append(peak)
            
            if ttp_list:
                ax.scatter(ttp_list, peak_list, marker=marker, c=color, 
                          s=80, alpha=0.85, edgecolors='white', linewidth=1)
    
    ax.set_xlabel(r'Time to peak $|I|$ (ms)')
    ax.set_ylabel(r'$|I_{peak}|$ (mA/cm²)')
    ax.set_title('E', loc='left', fontweight='bold', fontsize=14)
    ax.set_xscale('log')
    ax.set_yscale('log')
    
    # Clean tick labels
    ax.set_xticks([1, 10, 100, 1000])
    ax.set_xticklabels(['1', '10', '100', '1000'])
    ax.set_yticks([0.01, 0.1, 1, 10])
    ax.set_yticklabels(['0.01', '0.1', '1', '10'])
    
    # Two separate legends: channels (markers) and conditions (colors)
    marker_handles = [Line2D([0], [0], marker=CHANNEL_MARKERS[ch], color='gray', 
                            linestyle='None', markersize=8, label=CHANNEL_LABELS[ch]) 
                     for ch in channels]
    color_handles = [
        Line2D([0], [0], marker='o', color=PHYSIO_COLOR, linestyle='None', 
               markersize=8, label='Physiology'),
        Line2D([0], [0], marker='o', color=PATHO_COLOR, linestyle='None', 
               markersize=8, label='Pathology'),
    ]
    
    leg1 = ax.legend(handles=marker_handles, loc='upper left', fontsize=7, 
                    frameon=False, title='Channel', title_fontsize=7)
    ax.add_artist(leg1)
    ax.legend(handles=color_handles, loc='lower right', fontsize=7, 
             frameon=False, title='Condition', title_fontsize=7)
    
    plt.tight_layout()
    
    output_path = Path("Panel_E_Kinetics_Fingerprint.png")
    plt.savefig(output_path, dpi=300, bbox_inches='tight', facecolor='white')
    plt.savefig(output_path.with_suffix('.pdf'), bbox_inches='tight', facecolor='white')
    print(f"✓ Saved: {output_path}")
    plt.close()
    return output_path

if __name__ == "__main__":
    create_panel_E()