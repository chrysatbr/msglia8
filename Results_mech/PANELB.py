# -*- coding: utf-8 -*-
"""
Created on Wed Jan  7 21:48:26 2026

@author: tsimp
"""

#!/usr/bin/env python3
"""
Panel B: Stimulus Timeline (IMPROVED)
=====================================
- Mechanical shown as clear shaded rectangle
- No "Same input" annotation (goes to caption)
- Minimal: onset time and input form only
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
        'path': "piezo1/ohgomori 100.1/2500ms (real time 8.79s)/Piezo1_dynamics.txt",
        'columns': ['t', 'mforce', 'ipiezo', 'v', 'ica', 'ina', 'ik', 'Po', 'scaled_density'],
    },
    'trpa1': {
        'path': "trpa1/ohgomori 100.1/2500ms (real time 10s)/TRPA1_microglia_dynamics.txt",
        'columns': ['t', 'OxStress', 'Ca_i', 'Po', 'NFkB', 'TNFa', 'IL1b', 'ica', 'ina', 'ik', 'itrpa1'],
    },
    'trpv4': {
        'path': "trpv4/ohgomori 100.1/2500ms (real time 31s)/TRPV4_microglia_dynamics.txt",
        'columns': ['t', 'TNFa', 'TRPV4_expr', 'Po', 'NFkB', 'Cldn5', 'ICAM1', 'CCL2', 'ica', 'ina', 'ik', 'itrpv4'],
    },
}

# Colors
PIEZO_COLOR = '#1b7837'
TRPA1_COLOR = '#e41a1c'
TRPV4_COLOR = '#377eb8'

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

def load_data():
    data = {}
    
    # Piezo1
    df = pd.read_csv(BASE_PATH / DATASETS['piezo1']['path'], sep='\t', header=None, 
                     names=DATASETS['piezo1']['columns'])
    data['piezo1'] = df.apply(pd.to_numeric, errors='coerce')
    
    # TRPA1
    df = pd.read_csv(BASE_PATH / DATASETS['trpa1']['path'], sep=r'\s+', comment='#', 
                     header=None, names=DATASETS['trpa1']['columns'])
    data['trpa1'] = df.apply(pd.to_numeric, errors='coerce')
    
    # TRPV4
    df = pd.read_csv(BASE_PATH / DATASETS['trpv4']['path'], sep=r'\s+', comment='#', 
                     header=None, names=DATASETS['trpv4']['columns'])
    data['trpv4'] = df.apply(pd.to_numeric, errors='coerce')
    
    return data

def create_panel_B():
    data = load_data()
    t = data['piezo1']['t'].values
    
    fig, ax = plt.subplots(figsize=(4.5, 3.2))
    
    # === MECHANICAL FORCE ===
    # Show as prominent shaded rectangle with vertical lines for onset/offset
    mforce = data['piezo1']['mforce'].values
    mforce_max = mforce.max()
    
    # Find where force is significant (>10% of max)
    active = mforce > 0.1 * mforce_max
    if active.any():
        onset_idx = np.where(active)[0][0]
        offset_idx = np.where(active)[0][-1]
        onset_time = t[onset_idx]
        offset_time = t[offset_idx]
        
        # Shaded rectangle for mechanical stimulus duration
        ax.axvspan(onset_time, offset_time, alpha=0.25, color=PIEZO_COLOR, 
                   label='Mechanical (Piezo1/2)', zorder=1)
        # Vertical lines for onset and offset
        ax.axvline(onset_time, color=PIEZO_COLOR, linestyle='-', linewidth=1.5, alpha=0.8)
        ax.axvline(offset_time, color=PIEZO_COLOR, linestyle='--', linewidth=1, alpha=0.6)
    
    # === OxStress for TRPA1 ===
    oxstress = data['trpa1']['OxStress'].values
    oxstress_norm = (oxstress - oxstress.min()) / (oxstress.max() - oxstress.min() + 1e-10)
    ax.plot(t, oxstress_norm, color=TRPA1_COLOR, linewidth=1.8, label='OxStress (TRPA1)', zorder=2)
    
    # === TNF-α for TRPV4 ===
    tnfa = data['trpv4']['TNFa'].values
    tnfa_norm = (tnfa - tnfa.min()) / (tnfa.max() - tnfa.min() + 1e-10)
    ax.plot(t, tnfa_norm, color=TRPV4_COLOR, linewidth=1.8, label='TNF-α (TRPV4)', zorder=2)
    
    ax.set_xlabel('Time (ms)')
    ax.set_ylabel('Normalized Input (0–1)')
    ax.set_title('B', loc='left', fontweight='bold', fontsize=14)
    ax.set_xlim(0, 2500)
    ax.set_ylim(-0.05, 1.1)
    ax.legend(loc='upper right', fontsize=8, frameon=False)
    
    plt.tight_layout()
    
    output_path = Path("Panel_B_Stimulus_Timeline.png")
    plt.savefig(output_path, dpi=300, bbox_inches='tight', facecolor='white')
    plt.savefig(output_path.with_suffix('.pdf'), bbox_inches='tight', facecolor='white')
    print(f"✓ Saved: {output_path}")
    plt.close()
    return output_path

if __name__ == "__main__":
    create_panel_B()