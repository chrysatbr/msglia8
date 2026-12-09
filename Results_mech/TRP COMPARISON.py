# -*- coding: utf-8 -*-
"""
Created on Wed Jan  7 17:26:45 2026

@author: tsimp
"""

#!/usr/bin/env python3
"""
TRPA1 vs TRPV4: Comprehensive Comparison Analysis
===================================================
Correlation analysis, combined inflammatory response, kinetics comparison.

TRPA1 columns: t, OxStress, Ca_i, Po, NFkB, TNFa, IL1b, ica, ina, ik, itrpa1
TRPV4 columns: t, TNFa, TRPV4_expr, Po, NFkB, Cldn5, ICAM1, CCL2, ica, ina, ik, itrpv4
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from pathlib import Path
from scipy import stats
from scipy.ndimage import gaussian_filter1d
import matplotlib.patches as mpatches
from matplotlib.lines import Line2D
import warnings
warnings.filterwarnings('ignore')

# =============================================================================
# CONFIGURATION
# =============================================================================

BASE_PATH = Path("C:/Users/tsimp/msglia1-main/Results_mech")

# TRPA1 datasets
TRPA1_PHYSIOLOGY = {
    "Ohgomori 100.1": "trpa1/ohgomori 100.1/2500ms (real time 10s)/TRPA1_microglia_dynamics.txt",
    "Ohgomori 100.6": "trpa1/ohgomori 100.6/2500ms (real time 6s)/TRPA1_microglia_dynamics.txt",
    "Ohgomori 15": "trpa1/ohgomori 15/2500ms (real time 3s)/TRPA1_microglia_dynamics.txt",
}

TRPA1_PATHOLOGY = {
    "Tsirka M23": "trpa1/m23_tsirka/2500ms (real time 0.7s)/TRPA1_microglia_dynamics.txt",
    "Tsirka M30": "trpa1/m30_tsirka/2500ms (real time 0.42s)/TRPA1_microglia_dynamics.txt",
    "Tsirka M32": "trpa1/m32_tsirka/2500ms (real time 0.5s)/TRPA1_microglia_dynamics.txt",
}

# TRPV4 datasets
TRPV4_PHYSIOLOGY = {
    "Ohgomori 100.1": "trpv4/ohgomori 100.1/2500ms (real time 31s)/TRPV4_microglia_dynamics.txt",
    "Ohgomori 100.6": "trpv4/ohgomori 100.6/2500ms (real time 18.25s)/TRPV4_microglia_dynamics.txt",
    "Ohgomori 15": "trpv4/ohgomori 15/2500ms (real time 9s)/TRPV4_microglia_dynamics.txt",
}

TRPV4_PATHOLOGY = {
    "Tsirka M23": "trpv4/m23_tsirka/2500ms (real time 1.8s)/TRPV4_microglia_dynamics.txt",
    "Tsirka M30": "trpv4/m30_tssirka/2500ms (real time 1s)/TRPV4_microglia_dynamics.txt",
    "Tsirka M32": "trpv4/m32_tsirka/2500ms (real time 1.2s)/TRPV4_microglia_dynamics.txt",
}

TRPA1_COLUMNS = ['t', 'OxStress', 'Ca_i', 'Po', 'NFkB', 'TNFa', 'IL1b', 'ica', 'ina', 'ik', 'itrpa1']
TRPV4_COLUMNS = ['t', 'TNFa', 'TRPV4_expr', 'Po', 'NFkB', 'Cldn5', 'ICAM1', 'CCL2', 'ica', 'ina', 'ik', 'itrpv4']

# Nature style
plt.rcParams.update({
    'font.family': 'sans-serif',
    'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'],
    'font.size': 8,
    'axes.labelsize': 9,
    'axes.titlesize': 10,
    'axes.titleweight': 'bold',
    'axes.linewidth': 0.6,
    'axes.spines.top': False,
    'axes.spines.right': False,
    'legend.fontsize': 7,
    'legend.frameon': False,
    'figure.dpi': 300,
})

# Colors
TRPA1_COLOR = '#e41a1c'   # Red
TRPV4_COLOR = '#377eb8'   # Blue
PHYSIO_COLOR = '#4daf4a'  # Green
PATHO_COLOR = '#984ea3'   # Purple

# =============================================================================
# DATA LOADING
# =============================================================================

def load_trpa1(filepath):
    try:
        df = pd.read_csv(filepath, sep=r'\s+', comment='#', header=None, names=TRPA1_COLUMNS)
        df = df.apply(pd.to_numeric, errors='coerce')
        return df
    except:
        return None

def load_trpv4(filepath):
    try:
        df = pd.read_csv(filepath, sep=r'\s+', comment='#', header=None, names=TRPV4_COLUMNS)
        df = df.apply(pd.to_numeric, errors='coerce')
        return df
    except:
        return None

def load_all_data(base_path):
    """Load all TRPA1 and TRPV4 data."""
    data = {
        'trpa1_physio': {},
        'trpa1_patho': {},
        'trpv4_physio': {},
        'trpv4_patho': {},
    }
    
    for name, path in TRPA1_PHYSIOLOGY.items():
        df = load_trpa1(base_path / path)
        if df is not None:
            data['trpa1_physio'][name] = df
            
    for name, path in TRPA1_PATHOLOGY.items():
        df = load_trpa1(base_path / path)
        if df is not None:
            data['trpa1_patho'][name] = df
            
    for name, path in TRPV4_PHYSIOLOGY.items():
        df = load_trpv4(base_path / path)
        if df is not None:
            data['trpv4_physio'][name] = df
            
    for name, path in TRPV4_PATHOLOGY.items():
        df = load_trpv4(base_path / path)
        if df is not None:
            data['trpv4_patho'][name] = df
    
    return data

def extract_metrics(df, channel_type):
    """Extract key metrics from a dataset."""
    if channel_type == 'trpa1':
        return {
            'iPeak': df['itrpa1'].min(),
            'iCa_max': df['ica'].max(),
            'iNa_max': df['ina'].max(),
            'iK_min': df['ik'].min(),
            'Po_max': df['Po'].max(),
            'NFkB_max': df['NFkB'].max(),
            'TNFa_max': df['TNFa'].max(),
        }
    else:  # trpv4
        return {
            'iPeak': df['itrpv4'].min(),
            'iCa_max': df['ica'].max(),
            'iNa_max': df['ina'].max(),
            'iK_min': df['ik'].min(),
            'Po_max': df['Po'].max(),
            'NFkB_max': df['NFkB'].max(),
            'TNFa_max': df['TNFa'].max(),
        }

def compute_kinetics(df, current_col):
    """Compute kinetics metrics."""
    t = df['t'].values
    current = df[current_col].values
    
    # Time to peak
    peak_idx = np.argmin(current)
    time_to_peak = t[peak_idx]
    
    # Peak amplitude
    peak_amp = current[peak_idx]
    
    # Rise time (10-90%)
    baseline = current[0]
    peak = current[peak_idx]
    amp_10 = baseline + 0.1 * (peak - baseline)
    amp_90 = baseline + 0.9 * (peak - baseline)
    
    try:
        idx_10 = np.where(current <= amp_10)[0][0]
        idx_90 = np.where(current <= amp_90)[0][0]
        rise_time = t[idx_90] - t[idx_10]
    except:
        rise_time = np.nan
    
    # AUC
    auc = np.trapz(np.abs(current), t)
    
    return {
        'time_to_peak': time_to_peak,
        'peak_amp': peak_amp,
        'rise_time': rise_time,
        'auc': auc,
    }

# =============================================================================
# FIGURE 1: Direct Current Comparison
# =============================================================================

def create_current_comparison(data, output_dir):
    """Create TRPA1 vs TRPV4 current comparison."""
    
    fig = plt.figure(figsize=(7.2, 8))
    gs = GridSpec(3, 2, figure=fig, hspace=0.4, wspace=0.35)
    
    # =========================================================================
    # Panel A: Channel currents - Physiology
    # =========================================================================
    ax_a = fig.add_subplot(gs[0, 0])
    
    for name, df in data['trpa1_physio'].items():
        ax_a.plot(df['t'], df['itrpa1'], color=TRPA1_COLOR, alpha=0.7, linewidth=1.2)
    for name, df in data['trpv4_physio'].items():
        ax_a.plot(df['t'], df['itrpv4'], color=TRPV4_COLOR, alpha=0.7, linewidth=1.2)
    
    ax_a.set_xlabel('Time (ms)')
    ax_a.set_ylabel('Current (mA/cm²)')
    ax_a.set_title('Physiology: Channel Currents')
    ax_a.text(-0.12, 1.05, 'A', transform=ax_a.transAxes, fontsize=12, fontweight='bold')
    
    legend_a = [
        Line2D([0], [0], color=TRPA1_COLOR, linewidth=2, label='TRPA1'),
        Line2D([0], [0], color=TRPV4_COLOR, linewidth=2, label='TRPV4'),
    ]
    ax_a.legend(handles=legend_a, loc='lower right')
    
    # =========================================================================
    # Panel B: Channel currents - Pathology
    # =========================================================================
    ax_b = fig.add_subplot(gs[0, 1])
    
    for name, df in data['trpa1_patho'].items():
        ax_b.plot(df['t'], df['itrpa1'], color=TRPA1_COLOR, alpha=0.7, linewidth=1.2)
    for name, df in data['trpv4_patho'].items():
        ax_b.plot(df['t'], df['itrpv4'], color=TRPV4_COLOR, alpha=0.7, linewidth=1.2)
    
    ax_b.set_xlabel('Time (ms)')
    ax_b.set_ylabel('Current (mA/cm²)')
    ax_b.set_title('Pathology: Channel Currents')
    ax_b.text(-0.12, 1.05, 'B', transform=ax_b.transAxes, fontsize=12, fontweight='bold')
    
    # =========================================================================
    # Panel C: Calcium currents comparison
    # =========================================================================
    ax_c = fig.add_subplot(gs[1, 0])
    
    for name, df in data['trpa1_physio'].items():
        ax_c.plot(df['t'], df['ica'], color=TRPA1_COLOR, alpha=0.5, linewidth=1)
    for name, df in data['trpa1_patho'].items():
        ax_c.plot(df['t'], df['ica'], color=TRPA1_COLOR, alpha=0.8, linewidth=1, linestyle='--')
    for name, df in data['trpv4_physio'].items():
        ax_c.plot(df['t'], df['ica'], color=TRPV4_COLOR, alpha=0.5, linewidth=1)
    for name, df in data['trpv4_patho'].items():
        ax_c.plot(df['t'], df['ica'], color=TRPV4_COLOR, alpha=0.8, linewidth=1, linestyle='--')
    
    ax_c.set_xlabel('Time (ms)')
    ax_c.set_ylabel('$I_{Ca}$ (mA/cm²)')
    ax_c.set_title('Calcium Current Comparison')
    ax_c.text(-0.12, 1.05, 'C', transform=ax_c.transAxes, fontsize=12, fontweight='bold')
    
    # =========================================================================
    # Panel D: Sodium currents comparison
    # =========================================================================
    ax_d = fig.add_subplot(gs[1, 1])
    
    for name, df in data['trpa1_physio'].items():
        ax_d.plot(df['t'], df['ina'], color=TRPA1_COLOR, alpha=0.5, linewidth=1)
    for name, df in data['trpa1_patho'].items():
        ax_d.plot(df['t'], df['ina'], color=TRPA1_COLOR, alpha=0.8, linewidth=1, linestyle='--')
    for name, df in data['trpv4_physio'].items():
        ax_d.plot(df['t'], df['ina'], color=TRPV4_COLOR, alpha=0.5, linewidth=1)
    for name, df in data['trpv4_patho'].items():
        ax_d.plot(df['t'], df['ina'], color=TRPV4_COLOR, alpha=0.8, linewidth=1, linestyle='--')
    
    ax_d.set_xlabel('Time (ms)')
    ax_d.set_ylabel('$I_{Na}$ (mA/cm²)')
    ax_d.set_title('Sodium Current Comparison')
    ax_d.text(-0.12, 1.05, 'D', transform=ax_d.transAxes, fontsize=12, fontweight='bold')
    
    # =========================================================================
    # Panel E: Open Probability comparison
    # =========================================================================
    ax_e = fig.add_subplot(gs[2, 0])
    
    for name, df in data['trpa1_physio'].items():
        ax_e.plot(df['t'], df['Po'], color=TRPA1_COLOR, alpha=0.7, linewidth=1.2)
    for name, df in data['trpv4_physio'].items():
        ax_e.plot(df['t'], df['Po'], color=TRPV4_COLOR, alpha=0.7, linewidth=1.2)
    
    ax_e.set_xlabel('Time (ms)')
    ax_e.set_ylabel('Open Probability ($P_o$)')
    ax_e.set_title('Channel Gating Dynamics')
    ax_e.set_ylim(0, 1.1)
    ax_e.text(-0.12, 1.05, 'E', transform=ax_e.transAxes, fontsize=12, fontweight='bold')
    
    # =========================================================================
    # Panel F: Peak current scatter
    # =========================================================================
    ax_f = fig.add_subplot(gs[2, 1])
    
    # Extract peak currents for matched cells
    trpa1_peaks = []
    trpv4_peaks = []
    conditions = []
    
    for name in data['trpa1_physio'].keys():
        if name in data['trpv4_physio']:
            trpa1_peaks.append(np.abs(data['trpa1_physio'][name]['itrpa1'].min()))
            trpv4_peaks.append(np.abs(data['trpv4_physio'][name]['itrpv4'].min()))
            conditions.append('Physiology')
    
    for name in data['trpa1_patho'].keys():
        if name in data['trpv4_patho']:
            trpa1_peaks.append(np.abs(data['trpa1_patho'][name]['itrpa1'].min()))
            trpv4_peaks.append(np.abs(data['trpv4_patho'][name]['itrpv4'].min()))
            conditions.append('Pathology')
    
    colors = [PHYSIO_COLOR if c == 'Physiology' else PATHO_COLOR for c in conditions]
    ax_f.scatter(trpa1_peaks, trpv4_peaks, c=colors, s=80, alpha=0.8, edgecolors='white', linewidth=1)
    
    # Correlation
    if len(trpa1_peaks) >= 3:
        r, p = stats.pearsonr(trpa1_peaks, trpv4_peaks)
        z = np.polyfit(trpa1_peaks, trpv4_peaks, 1)
        x_line = np.linspace(min(trpa1_peaks), max(trpa1_peaks), 100)
        ax_f.plot(x_line, np.polyval(z, x_line), '--', color='gray', alpha=0.5)
        ax_f.text(0.05, 0.95, f'r = {r:.3f}\np = {p:.3f}', transform=ax_f.transAxes, 
                 fontsize=8, va='top')
    
    ax_f.set_xlabel('|TRPA1 Peak| (mA/cm²)')
    ax_f.set_ylabel('|TRPV4 Peak| (mA/cm²)')
    ax_f.set_title('TRPA1 vs TRPV4 Correlation')
    ax_f.text(-0.12, 1.05, 'F', transform=ax_f.transAxes, fontsize=12, fontweight='bold')
    
    # Legend
    legend_f = [
        Line2D([0], [0], marker='o', color='w', markerfacecolor=PHYSIO_COLOR, markersize=8, label='Physiology'),
        Line2D([0], [0], marker='o', color='w', markerfacecolor=PATHO_COLOR, markersize=8, label='Pathology'),
    ]
    ax_f.legend(handles=legend_f, loc='lower right')
    
    plt.suptitle('TRPA1 vs TRPV4: Direct Comparison', fontsize=12, fontweight='bold', y=0.98)
    
    save_path = output_dir / 'Figure_TRPA1_TRPV4_Comparison.png'
    plt.savefig(save_path, dpi=300, bbox_inches='tight', facecolor='white')
    plt.close()
    
    print(f"✓ Saved: {save_path.name}")

# =============================================================================
# FIGURE 2: Inflammatory Response Comparison
# =============================================================================

def create_inflammatory_comparison(data, output_dir):
    """Compare inflammatory markers between TRPA1 and TRPV4."""
    
    fig = plt.figure(figsize=(7.2, 6))
    gs = GridSpec(2, 2, figure=fig, hspace=0.4, wspace=0.35)
    
    # =========================================================================
    # Panel A: NFkB comparison
    # =========================================================================
    ax_a = fig.add_subplot(gs[0, 0])
    
    for name, df in data['trpa1_physio'].items():
        ax_a.plot(df['t'], df['NFkB'], color=TRPA1_COLOR, alpha=0.7, linewidth=1.2)
    for name, df in data['trpv4_physio'].items():
        ax_a.plot(df['t'], df['NFkB'], color=TRPV4_COLOR, alpha=0.7, linewidth=1.2)
    
    ax_a.set_xlabel('Time (ms)')
    ax_a.set_ylabel('NF-κB Activation')
    ax_a.set_title('NF-κB: TRPA1 vs TRPV4')
    ax_a.text(-0.12, 1.05, 'A', transform=ax_a.transAxes, fontsize=12, fontweight='bold')
    
    legend_a = [
        Line2D([0], [0], color=TRPA1_COLOR, linewidth=2, label='TRPA1'),
        Line2D([0], [0], color=TRPV4_COLOR, linewidth=2, label='TRPV4'),
    ]
    ax_a.legend(handles=legend_a, loc='best')
    
    # =========================================================================
    # Panel B: TNFa comparison
    # =========================================================================
    ax_b = fig.add_subplot(gs[0, 1])
    
    for name, df in data['trpa1_physio'].items():
        ax_b.plot(df['t'], df['TNFa'], color=TRPA1_COLOR, alpha=0.7, linewidth=1.2)
    for name, df in data['trpv4_physio'].items():
        ax_b.plot(df['t'], df['TNFa'], color=TRPV4_COLOR, alpha=0.7, linewidth=1.2)
    
    ax_b.set_xlabel('Time (ms)')
    ax_b.set_ylabel('TNF-α')
    ax_b.set_title('TNF-α: TRPA1 vs TRPV4')
    ax_b.text(-0.12, 1.05, 'B', transform=ax_b.transAxes, fontsize=12, fontweight='bold')
    
    # =========================================================================
    # Panel C: Bar comparison - Peak metrics
    # =========================================================================
    ax_c = fig.add_subplot(gs[1, 0])
    
    # Extract peak values
    trpa1_nfkb = [df['NFkB'].max() for df in data['trpa1_physio'].values()]
    trpv4_nfkb = [df['NFkB'].max() for df in data['trpv4_physio'].values()]
    
    x = np.arange(2)
    width = 0.35
    
    means = [np.mean(trpa1_nfkb), np.mean(trpv4_nfkb)]
    stds = [np.std(trpa1_nfkb), np.std(trpv4_nfkb)]
    
    bars = ax_c.bar(x, means, width, yerr=stds, color=[TRPA1_COLOR, TRPV4_COLOR], 
                   capsize=5, alpha=0.8, edgecolor='black', linewidth=0.5)
    
    ax_c.set_xticks(x)
    ax_c.set_xticklabels(['TRPA1', 'TRPV4'])
    ax_c.set_ylabel('Max NF-κB')
    ax_c.set_title('NF-κB Peak Comparison')
    ax_c.text(-0.12, 1.05, 'C', transform=ax_c.transAxes, fontsize=12, fontweight='bold')
    
    # =========================================================================
    # Panel D: TNFa peak comparison
    # =========================================================================
    ax_d = fig.add_subplot(gs[1, 1])
    
    trpa1_tnf = [df['TNFa'].max() for df in data['trpa1_physio'].values()]
    trpv4_tnf = [df['TNFa'].max() for df in data['trpv4_physio'].values()]
    
    means = [np.mean(trpa1_tnf), np.mean(trpv4_tnf)]
    stds = [np.std(trpa1_tnf), np.std(trpv4_tnf)]
    
    bars = ax_d.bar(x, means, width, yerr=stds, color=[TRPA1_COLOR, TRPV4_COLOR], 
                   capsize=5, alpha=0.8, edgecolor='black', linewidth=0.5)
    
    ax_d.set_xticks(x)
    ax_d.set_xticklabels(['TRPA1', 'TRPV4'])
    ax_d.set_ylabel('Max TNF-α')
    ax_d.set_title('TNF-α Peak Comparison')
    ax_d.text(-0.12, 1.05, 'D', transform=ax_d.transAxes, fontsize=12, fontweight='bold')
    
    plt.suptitle('TRPA1 vs TRPV4: Inflammatory Response', fontsize=12, fontweight='bold', y=0.98)
    
    save_path = output_dir / 'Figure_TRPA1_TRPV4_Inflammatory.png'
    plt.savefig(save_path, dpi=300, bbox_inches='tight', facecolor='white')
    plt.close()
    
    print(f"✓ Saved: {save_path.name}")

# =============================================================================
# FIGURE 3: Kinetics Comparison
# =============================================================================

def create_kinetics_comparison(data, output_dir):
    """Compare channel kinetics between TRPA1 and TRPV4."""
    
    fig = plt.figure(figsize=(7.2, 8))
    gs = GridSpec(3, 2, figure=fig, hspace=0.4, wspace=0.4)
    
    # Compute kinetics for all cells
    kinetics_data = []
    
    for name, df in data['trpa1_physio'].items():
        k = compute_kinetics(df, 'itrpa1')
        kinetics_data.append({
            'Cell': name, 'Channel': 'TRPA1', 'Condition': 'Physiology', **k
        })
    for name, df in data['trpa1_patho'].items():
        k = compute_kinetics(df, 'itrpa1')
        kinetics_data.append({
            'Cell': name, 'Channel': 'TRPA1', 'Condition': 'Pathology', **k
        })
    for name, df in data['trpv4_physio'].items():
        k = compute_kinetics(df, 'itrpv4')
        kinetics_data.append({
            'Cell': name, 'Channel': 'TRPV4', 'Condition': 'Physiology', **k
        })
    for name, df in data['trpv4_patho'].items():
        k = compute_kinetics(df, 'itrpv4')
        kinetics_data.append({
            'Cell': name, 'Channel': 'TRPV4', 'Condition': 'Pathology', **k
        })
    
    kinetics_df = pd.DataFrame(kinetics_data)
    
    # =========================================================================
    # Panel A: Time to Peak
    # =========================================================================
    ax_a = fig.add_subplot(gs[0, 0])
    
    trpa1_ttp = kinetics_df[kinetics_df['Channel'] == 'TRPA1']['time_to_peak']
    trpv4_ttp = kinetics_df[kinetics_df['Channel'] == 'TRPV4']['time_to_peak']
    
    bp = ax_a.boxplot([trpa1_ttp, trpv4_ttp], labels=['TRPA1', 'TRPV4'], patch_artist=True)
    bp['boxes'][0].set_facecolor(TRPA1_COLOR)
    bp['boxes'][1].set_facecolor(TRPV4_COLOR)
    for box in bp['boxes']:
        box.set_alpha(0.7)
    
    ax_a.set_ylabel('Time to Peak (ms)')
    ax_a.set_title('Activation Speed')
    ax_a.text(-0.15, 1.05, 'A', transform=ax_a.transAxes, fontsize=12, fontweight='bold')
    
    # =========================================================================
    # Panel B: Peak Amplitude
    # =========================================================================
    ax_b = fig.add_subplot(gs[0, 1])
    
    trpa1_amp = np.abs(kinetics_df[kinetics_df['Channel'] == 'TRPA1']['peak_amp'])
    trpv4_amp = np.abs(kinetics_df[kinetics_df['Channel'] == 'TRPV4']['peak_amp'])
    
    bp = ax_b.boxplot([trpa1_amp, trpv4_amp], labels=['TRPA1', 'TRPV4'], patch_artist=True)
    bp['boxes'][0].set_facecolor(TRPA1_COLOR)
    bp['boxes'][1].set_facecolor(TRPV4_COLOR)
    for box in bp['boxes']:
        box.set_alpha(0.7)
    
    ax_b.set_ylabel('|Peak Current| (mA/cm²)')
    ax_b.set_title('Current Amplitude')
    ax_b.text(-0.15, 1.05, 'B', transform=ax_b.transAxes, fontsize=12, fontweight='bold')
    
    # =========================================================================
    # Panel C: AUC (Total Charge)
    # =========================================================================
    ax_c = fig.add_subplot(gs[1, 0])
    
    trpa1_auc = kinetics_df[kinetics_df['Channel'] == 'TRPA1']['auc']
    trpv4_auc = kinetics_df[kinetics_df['Channel'] == 'TRPV4']['auc']
    
    bp = ax_c.boxplot([trpa1_auc, trpv4_auc], labels=['TRPA1', 'TRPV4'], patch_artist=True)
    bp['boxes'][0].set_facecolor(TRPA1_COLOR)
    bp['boxes'][1].set_facecolor(TRPV4_COLOR)
    for box in bp['boxes']:
        box.set_alpha(0.7)
    
    ax_c.set_ylabel('AUC (mA·ms/cm²)')
    ax_c.set_title('Total Charge Transfer')
    ax_c.text(-0.15, 1.05, 'C', transform=ax_c.transAxes, fontsize=12, fontweight='bold')
    
    # =========================================================================
    # Panel D: Physiology vs Pathology - TRPA1
    # =========================================================================
    ax_d = fig.add_subplot(gs[1, 1])
    
    trpa1_physio_amp = np.abs(kinetics_df[(kinetics_df['Channel'] == 'TRPA1') & 
                                          (kinetics_df['Condition'] == 'Physiology')]['peak_amp'])
    trpa1_patho_amp = np.abs(kinetics_df[(kinetics_df['Channel'] == 'TRPA1') & 
                                         (kinetics_df['Condition'] == 'Pathology')]['peak_amp'])
    trpv4_physio_amp = np.abs(kinetics_df[(kinetics_df['Channel'] == 'TRPV4') & 
                                          (kinetics_df['Condition'] == 'Physiology')]['peak_amp'])
    trpv4_patho_amp = np.abs(kinetics_df[(kinetics_df['Channel'] == 'TRPV4') & 
                                         (kinetics_df['Condition'] == 'Pathology')]['peak_amp'])
    
    x = np.arange(2)
    width = 0.35
    
    ax_d.bar(x - width/2, [trpa1_physio_amp.mean(), trpv4_physio_amp.mean()], width, 
            yerr=[trpa1_physio_amp.std(), trpv4_physio_amp.std()],
            label='Physiology', color=PHYSIO_COLOR, alpha=0.8, capsize=3)
    ax_d.bar(x + width/2, [trpa1_patho_amp.mean(), trpv4_patho_amp.mean()], width,
            yerr=[trpa1_patho_amp.std(), trpv4_patho_amp.std()],
            label='Pathology', color=PATHO_COLOR, alpha=0.8, capsize=3)
    
    ax_d.set_xticks(x)
    ax_d.set_xticklabels(['TRPA1', 'TRPV4'])
    ax_d.set_ylabel('|Peak Current| (mA/cm²)')
    ax_d.set_title('Condition Comparison')
    ax_d.legend()
    ax_d.text(-0.15, 1.05, 'D', transform=ax_d.transAxes, fontsize=12, fontweight='bold')
    
    # =========================================================================
    # Panel E: Ratio TRPV4/TRPA1 per cell
    # =========================================================================
    ax_e = fig.add_subplot(gs[2, 0])
    
    ratios_physio = []
    ratios_patho = []
    cell_names = []
    
    for name in data['trpa1_physio'].keys():
        if name in data['trpv4_physio']:
            trpa1_peak = np.abs(data['trpa1_physio'][name]['itrpa1'].min())
            trpv4_peak = np.abs(data['trpv4_physio'][name]['itrpv4'].min())
            if trpa1_peak > 0:
                ratios_physio.append(trpv4_peak / trpa1_peak)
                cell_names.append(name)
    
    for name in data['trpa1_patho'].keys():
        if name in data['trpv4_patho']:
            trpa1_peak = np.abs(data['trpa1_patho'][name]['itrpa1'].min())
            trpv4_peak = np.abs(data['trpv4_patho'][name]['itrpv4'].min())
            if trpa1_peak > 0:
                ratios_patho.append(trpv4_peak / trpa1_peak)
    
    bp = ax_e.boxplot([ratios_physio, ratios_patho], labels=['Physiology', 'Pathology'], 
                     patch_artist=True)
    bp['boxes'][0].set_facecolor(PHYSIO_COLOR)
    bp['boxes'][1].set_facecolor(PATHO_COLOR)
    for box in bp['boxes']:
        box.set_alpha(0.7)
    
    ax_e.axhline(y=1, color='gray', linestyle='--', alpha=0.5)
    ax_e.set_ylabel('TRPV4/TRPA1 Ratio')
    ax_e.set_title('Current Ratio by Condition')
    ax_e.text(-0.15, 1.05, 'E', transform=ax_e.transAxes, fontsize=12, fontweight='bold')
    
    # =========================================================================
    # Panel F: Summary statistics table
    # =========================================================================
    ax_f = fig.add_subplot(gs[2, 1])
    ax_f.axis('off')
    
    # Create summary table
    summary = kinetics_df.groupby('Channel').agg({
        'time_to_peak': ['mean', 'std'],
        'peak_amp': lambda x: np.mean(np.abs(x)),
        'auc': ['mean', 'std'],
    }).round(2)
    
    table_data = [
        ['Metric', 'TRPA1', 'TRPV4'],
        ['Time to Peak (ms)', f'{trpa1_ttp.mean():.0f}±{trpa1_ttp.std():.0f}', 
         f'{trpv4_ttp.mean():.0f}±{trpv4_ttp.std():.0f}'],
        ['Peak Current (mA/cm²)', f'{trpa1_amp.mean():.1f}±{trpa1_amp.std():.1f}', 
         f'{trpv4_amp.mean():.1f}±{trpv4_amp.std():.1f}'],
        ['AUC (mA·ms/cm²)', f'{trpa1_auc.mean():.0f}±{trpa1_auc.std():.0f}', 
         f'{trpv4_auc.mean():.0f}±{trpv4_auc.std():.0f}'],
        ['TRPV4/TRPA1 Ratio', f'{np.mean(ratios_physio):.2f} (Physio)', 
         f'{np.mean(ratios_patho):.2f} (Patho)'],
    ]
    
    table = ax_f.table(cellText=table_data, loc='center', cellLoc='center')
    table.auto_set_font_size(False)
    table.set_fontsize(8)
    table.scale(1.2, 1.5)
    
    # Color header row
    for i in range(3):
        table[(0, i)].set_facecolor('#f0f0f0')
        table[(0, i)].set_text_props(fontweight='bold')
    
    ax_f.set_title('Summary Statistics', fontsize=10, fontweight='bold', pad=20)
    ax_f.text(-0.05, 1.05, 'F', transform=ax_f.transAxes, fontsize=12, fontweight='bold')
    
    plt.suptitle('TRPA1 vs TRPV4: Kinetics Analysis', fontsize=12, fontweight='bold', y=0.98)
    
    save_path = output_dir / 'Figure_TRPA1_TRPV4_Kinetics.png'
    plt.savefig(save_path, dpi=300, bbox_inches='tight', facecolor='white')
    plt.close()
    
    print(f"✓ Saved: {save_path.name}")
    
    # Save kinetics data
    kinetics_df.to_csv(output_dir / 'TRPA1_TRPV4_kinetics.csv', index=False)
    print(f"✓ Saved: TRPA1_TRPV4_kinetics.csv")

# =============================================================================
# FIGURE 4: Correlation Heatmap
# =============================================================================

def create_correlation_heatmap(data, output_dir):
    """Create correlation heatmap for all metrics."""
    
    fig, axes = plt.subplots(1, 2, figsize=(10, 5))
    
    # Collect all metrics for matched cells
    metrics_physio = []
    metrics_patho = []
    
    for name in data['trpa1_physio'].keys():
        if name in data['trpv4_physio']:
            df_a = data['trpa1_physio'][name]
            df_v = data['trpv4_physio'][name]
            metrics_physio.append({
                'TRPA1_iPeak': np.abs(df_a['itrpa1'].min()),
                'TRPV4_iPeak': np.abs(df_v['itrpv4'].min()),
                'TRPA1_iCa': df_a['ica'].max(),
                'TRPV4_iCa': df_v['ica'].max(),
                'TRPA1_iNa': df_a['ina'].max(),
                'TRPV4_iNa': df_v['ina'].max(),
                'TRPA1_Po': df_a['Po'].max(),
                'TRPV4_Po': df_v['Po'].max(),
            })
    
    for name in data['trpa1_patho'].keys():
        if name in data['trpv4_patho']:
            df_a = data['trpa1_patho'][name]
            df_v = data['trpv4_patho'][name]
            metrics_patho.append({
                'TRPA1_iPeak': np.abs(df_a['itrpa1'].min()),
                'TRPV4_iPeak': np.abs(df_v['itrpv4'].min()),
                'TRPA1_iCa': df_a['ica'].max(),
                'TRPV4_iCa': df_v['ica'].max(),
                'TRPA1_iNa': df_a['ina'].max(),
                'TRPV4_iNa': df_v['ina'].max(),
                'TRPA1_Po': df_a['Po'].max(),
                'TRPV4_Po': df_v['Po'].max(),
            })
    
    # Physiology heatmap
    df_physio = pd.DataFrame(metrics_physio)
    corr_physio = df_physio.corr()
    
    im1 = axes[0].imshow(corr_physio, cmap='RdBu_r', vmin=-1, vmax=1)
    axes[0].set_xticks(range(len(corr_physio.columns)))
    axes[0].set_yticks(range(len(corr_physio.columns)))
    axes[0].set_xticklabels(corr_physio.columns, rotation=45, ha='right', fontsize=7)
    axes[0].set_yticklabels(corr_physio.columns, fontsize=7)
    axes[0].set_title('Physiology\nCorrelations', fontsize=10, fontweight='bold')
    
    for i in range(len(corr_physio)):
        for j in range(len(corr_physio)):
            text = axes[0].text(j, i, f'{corr_physio.iloc[i, j]:.2f}', ha='center', va='center', 
                               fontsize=6, color='white' if abs(corr_physio.iloc[i, j]) > 0.5 else 'black')
    
    # Pathology heatmap
    df_patho = pd.DataFrame(metrics_patho)
    corr_patho = df_patho.corr()
    
    im2 = axes[1].imshow(corr_patho, cmap='RdBu_r', vmin=-1, vmax=1)
    axes[1].set_xticks(range(len(corr_patho.columns)))
    axes[1].set_yticks(range(len(corr_patho.columns)))
    axes[1].set_xticklabels(corr_patho.columns, rotation=45, ha='right', fontsize=7)
    axes[1].set_yticklabels(corr_patho.columns, fontsize=7)
    axes[1].set_title('Pathology\nCorrelations', fontsize=10, fontweight='bold')
    
    for i in range(len(corr_patho)):
        for j in range(len(corr_patho)):
            text = axes[1].text(j, i, f'{corr_patho.iloc[i, j]:.2f}', ha='center', va='center', 
                               fontsize=6, color='white' if abs(corr_patho.iloc[i, j]) > 0.5 else 'black')
    
    fig.colorbar(im2, ax=axes, shrink=0.6, label='Correlation')
    
    plt.suptitle('TRPA1 vs TRPV4: Cross-Channel Correlations', fontsize=12, fontweight='bold')
    plt.tight_layout()
    
    save_path = output_dir / 'Figure_TRPA1_TRPV4_Correlation_Heatmap.png'
    plt.savefig(save_path, dpi=300, bbox_inches='tight', facecolor='white')
    plt.close()
    
    print(f"✓ Saved: {save_path.name}")

# =============================================================================
# FIGURE 5: All 4 Channels Comparison
# =============================================================================

def create_all_channels_comparison(data, output_dir):
    """Create comparison including Piezo1 and Piezo2 if available."""
    
    # Try to load Piezo data
    piezo1_physio = {}
    piezo2_physio = {}
    
    PIEZO1_COLUMNS = ['t', 'mforce', 'ipiezo', 'v', 'ica', 'ina', 'ik', 'Po', 'scaled_density']
    PIEZO2_COLUMNS = ['t', 'mforce', 'ipiezo', 'v', 'ica', 'ina', 'ik', 'Po', 'scaled_density']
    
    piezo1_paths = {
        "Ohgomori 100.1": "piezo1/ohgomori 100.1/2500ms (real time 8.79s)/Piezo1_dynamics.txt",
        "Ohgomori 100.6": "piezo1/ohgomori 100.6/2500ms (real time 4s)/Piezo1_dynamics.txt",
        "Ohgomori 15": "piezo1/ohgomori 15/2500ms (real time 1.98s)/Piezo1_dynamics.txt",
    }
    
    piezo2_paths = {
        "Ohgomori 100.1": "piezo2/ohgomori 100.1/2500ms (real time 8.79s)/Piezo2_dynamics.txt",
        "Ohgomori 100.6": "piezo2/ohgomori 100.6/2500ms (real time 4s)/Piezo2_dynamics.txt",
        "Ohgomori 15": "piezo2/ohgomori 15/2500ms (real time 1.98s)/Piezo2_dynamics.txt",
    }
    
    for name, path in piezo1_paths.items():
        try:
            df = pd.read_csv(BASE_PATH / path, sep='\t', header=None, names=PIEZO1_COLUMNS)
            df = df.apply(pd.to_numeric, errors='coerce')
            piezo1_physio[name] = df
        except:
            pass
    
    for name, path in piezo2_paths.items():
        try:
            df = pd.read_csv(BASE_PATH / path, sep='\t', header=None, names=PIEZO2_COLUMNS)
            df = df.apply(pd.to_numeric, errors='coerce')
            piezo2_physio[name] = df
        except:
            pass
    
    if not piezo1_physio:
        print("⚠ Piezo1/2 data not found, skipping all-channel comparison")
        return
    
    fig = plt.figure(figsize=(7.2, 8))
    gs = GridSpec(3, 2, figure=fig, hspace=0.4, wspace=0.35)
    
    colors = {
        'Piezo1': '#1b7837',
        'Piezo2': '#762a83',
        'TRPA1': '#e41a1c',
        'TRPV4': '#377eb8',
    }
    
    # =========================================================================
    # Panel A: All channel currents overlay
    # =========================================================================
    ax_a = fig.add_subplot(gs[0, :])
    
    for name, df in piezo1_physio.items():
        ax_a.plot(df['t'], df['ipiezo'], color=colors['Piezo1'], alpha=0.6, linewidth=1)
    for name, df in piezo2_physio.items():
        ax_a.plot(df['t'], df['ipiezo'], color=colors['Piezo2'], alpha=0.6, linewidth=1)
    for name, df in data['trpa1_physio'].items():
        ax_a.plot(df['t'], df['itrpa1'], color=colors['TRPA1'], alpha=0.6, linewidth=1)
    for name, df in data['trpv4_physio'].items():
        ax_a.plot(df['t'], df['itrpv4'], color=colors['TRPV4'], alpha=0.6, linewidth=1)
    
    ax_a.set_xlabel('Time (ms)')
    ax_a.set_ylabel('Channel Current (mA/cm²)')
    ax_a.set_title('All Mechanosensitive Channels: Current Dynamics (Physiology)')
    ax_a.text(-0.05, 1.05, 'A', transform=ax_a.transAxes, fontsize=12, fontweight='bold')
    
    legend_a = [Line2D([0], [0], color=c, linewidth=2, label=n) for n, c in colors.items()]
    ax_a.legend(handles=legend_a, loc='lower right', ncol=2)
    
    # =========================================================================
    # Panel B: Peak current comparison
    # =========================================================================
    ax_b = fig.add_subplot(gs[1, 0])
    
    channel_peaks = {
        'Piezo1': [np.abs(df['ipiezo'].min()) for df in piezo1_physio.values()],
        'Piezo2': [np.abs(df['ipiezo'].min()) for df in piezo2_physio.values()],
        'TRPA1': [np.abs(df['itrpa1'].min()) for df in data['trpa1_physio'].values()],
        'TRPV4': [np.abs(df['itrpv4'].min()) for df in data['trpv4_physio'].values()],
    }
    
    x = np.arange(4)
    means = [np.mean(channel_peaks[ch]) for ch in colors.keys()]
    stds = [np.std(channel_peaks[ch]) for ch in colors.keys()]
    
    bars = ax_b.bar(x, means, yerr=stds, color=list(colors.values()), 
                   capsize=5, alpha=0.8, edgecolor='black', linewidth=0.5)
    
    ax_b.set_xticks(x)
    ax_b.set_xticklabels(list(colors.keys()), rotation=15)
    ax_b.set_ylabel('|Peak Current| (mA/cm²)')
    ax_b.set_title('Peak Current Magnitude')
    ax_b.text(-0.15, 1.05, 'B', transform=ax_b.transAxes, fontsize=12, fontweight='bold')
    
    # =========================================================================
    # Panel C: iCa comparison
    # =========================================================================
    ax_c = fig.add_subplot(gs[1, 1])
    
    channel_ica = {
        'Piezo1': [df['ica'].max() for df in piezo1_physio.values()],
        'Piezo2': [df['ica'].max() for df in piezo2_physio.values()],
        'TRPA1': [df['ica'].max() for df in data['trpa1_physio'].values()],
        'TRPV4': [df['ica'].max() for df in data['trpv4_physio'].values()],
    }
    
    means = [np.mean(channel_ica[ch]) for ch in colors.keys()]
    stds = [np.std(channel_ica[ch]) for ch in colors.keys()]
    
    bars = ax_c.bar(x, means, yerr=stds, color=list(colors.values()), 
                   capsize=5, alpha=0.8, edgecolor='black', linewidth=0.5)
    
    ax_c.set_xticks(x)
    ax_c.set_xticklabels(list(colors.keys()), rotation=15)
    ax_c.set_ylabel('Max $I_{Ca}$ (mA/cm²)')
    ax_c.set_title('Calcium Current')
    ax_c.text(-0.15, 1.05, 'C', transform=ax_c.transAxes, fontsize=12, fontweight='bold')
    
    # =========================================================================
    # Panel D: Relative contribution pie chart
    # =========================================================================
    ax_d = fig.add_subplot(gs[2, 0])
    
    total_peaks = [np.mean(channel_peaks[ch]) for ch in colors.keys()]
    ax_d.pie(total_peaks, labels=list(colors.keys()), colors=list(colors.values()),
            autopct='%1.1f%%', startangle=90, textprops={'fontsize': 8})
    ax_d.set_title('Relative Current Contribution')
    ax_d.text(-0.15, 1.05, 'D', transform=ax_d.transAxes, fontsize=12, fontweight='bold')
    
    # =========================================================================
    # Panel E: Summary table
    # =========================================================================
    ax_e = fig.add_subplot(gs[2, 1])
    ax_e.axis('off')
    
    table_data = [
        ['Channel', 'iPeak', 'iCa', 'iNa'],
    ]
    
    channel_ina = {
        'Piezo1': [df['ina'].max() for df in piezo1_physio.values()],
        'Piezo2': [df['ina'].max() for df in piezo2_physio.values()],
        'TRPA1': [df['ina'].max() for df in data['trpa1_physio'].values()],
        'TRPV4': [df['ina'].max() for df in data['trpv4_physio'].values()],
    }
    
    for ch in colors.keys():
        table_data.append([
            ch,
            f'{np.mean(channel_peaks[ch]):.2f}',
            f'{np.mean(channel_ica[ch]):.2f}',
            f'{np.mean(channel_ina[ch]):.2f}',
        ])
    
    table = ax_e.table(cellText=table_data, loc='center', cellLoc='center')
    table.auto_set_font_size(False)
    table.set_fontsize(9)
    table.scale(1.2, 1.5)
    
    for i in range(4):
        table[(0, i)].set_facecolor('#f0f0f0')
        table[(0, i)].set_text_props(fontweight='bold')
    
    ax_e.set_title('Current Summary (mA/cm²)', fontsize=10, fontweight='bold', pad=20)
    ax_e.text(-0.05, 1.05, 'E', transform=ax_e.transAxes, fontsize=12, fontweight='bold')
    
    plt.suptitle('All Mechanosensitive Channels: Comparative Analysis', fontsize=12, fontweight='bold', y=0.98)
    
    save_path = output_dir / 'Figure_All_Channels_Comparison.png'
    plt.savefig(save_path, dpi=300, bbox_inches='tight', facecolor='white')
    plt.close()
    
    print(f"✓ Saved: {save_path.name}")

# =============================================================================
# MAIN
# =============================================================================

def main():
    print("=" * 60)
    print("TRPA1 vs TRPV4: Comprehensive Analysis")
    print("=" * 60)
    
    output_dir = Path("trpa1_trpv4_comparison")
    output_dir.mkdir(exist_ok=True)
    
    # Load data
    print("\n[1] Loading data...")
    data = load_all_data(BASE_PATH)
    print(f"    TRPA1 Physiology: {len(data['trpa1_physio'])} cells")
    print(f"    TRPA1 Pathology: {len(data['trpa1_patho'])} cells")
    print(f"    TRPV4 Physiology: {len(data['trpv4_physio'])} cells")
    print(f"    TRPV4 Pathology: {len(data['trpv4_patho'])} cells")
    
    if not all([data['trpa1_physio'], data['trpa1_patho'], data['trpv4_physio'], data['trpv4_patho']]):
        print("Error: Missing data!")
        return
    
    # Generate figures
    print("\n[2] Creating current comparison figure...")
    create_current_comparison(data, output_dir)
    
    print("\n[3] Creating inflammatory comparison figure...")
    create_inflammatory_comparison(data, output_dir)
    
    print("\n[4] Creating kinetics comparison figure...")
    create_kinetics_comparison(data, output_dir)
    
    print("\n[5] Creating correlation heatmap...")
    create_correlation_heatmap(data, output_dir)
    
    print("\n[6] Creating all-channels comparison...")
    create_all_channels_comparison(data, output_dir)
    
    print("\n" + "=" * 60)
    print(f"Complete! Files saved in: {output_dir}/")
    print("=" * 60)

if __name__ == "__main__":
    main()