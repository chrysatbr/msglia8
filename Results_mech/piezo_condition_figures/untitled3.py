# -*- coding: utf-8 -*-
"""
Created on Wed Jan  7 16:19:44 2026

@author: tsimp
"""

#!/usr/bin/env python3
"""
Piezo1 vs Piezo2: Correlation by Condition
==========================================
Compare Piezo1 vs Piezo2 separately for:
- Physiology (Ohgomori models)
- Pathology (Tsirka models)
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from pathlib import Path
from scipy import stats
import warnings
warnings.filterwarnings('ignore')

# =============================================================================
# CONFIGURATION
# =============================================================================

BASE_PATH = Path("C:/Users/tsimp/msglia1-main/Results_mech")

# Piezo1 datasets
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

# Piezo2 datasets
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

# Nature style
plt.rcParams.update({
    'font.family': 'sans-serif',
    'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'],
    'font.size': 9,
    'axes.labelsize': 10,
    'axes.titlesize': 11,
    'axes.titleweight': 'bold',
    'axes.linewidth': 0.8,
    'legend.fontsize': 8,
    'legend.frameon': False,
    'figure.dpi': 300,
})

# Colors
PHYSIO_COLOR = '#2166ac'  # Blue
PATHO_COLOR = '#b2182b'   # Red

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

def load_condition_data(base_path, p1_dict, p2_dict):
    """Load matched Piezo1 and Piezo2 data for a condition."""
    data = []
    for name in p1_dict.keys():
        if name in p2_dict:
            df1 = load_dataset(base_path / p1_dict[name])
            df2 = load_dataset(base_path / p2_dict[name])
            if df1 is not None and df2 is not None:
                data.append({
                    'name': name,
                    'piezo1': df1,
                    'piezo2': df2
                })
    return data

def extract_metrics(df):
    """Extract key metrics from a dataset."""
    return {
        'iPiezo_peak': df['ipiezo'].min(),
        'iPiezo_auc': np.trapz(np.abs(df['ipiezo']), df['t']),
        'iCa_max': df['ica'].max(),
        'iNa_max': df['ina'].max(),
        'iK_min': df['ik'].min(),
        'Po_max': df['Po'].max(),
        'V_rest': df['v'].iloc[0],
        'V_final': df['v'].iloc[-1],
        'delta_V': df['v'].iloc[-1] - df['v'].iloc[0],
    }

# =============================================================================
# MAIN FIGURE: Piezo1 vs Piezo2 by Condition
# =============================================================================

def create_condition_comparison_figure(physio_data, patho_data, output_dir):
    """Create comprehensive Piezo1 vs Piezo2 comparison by condition."""
    
    fig = plt.figure(figsize=(12, 10))
    gs = GridSpec(3, 3, figure=fig, hspace=0.4, wspace=0.35)
    
    # Extract metrics
    physio_metrics = []
    for d in physio_data:
        m1 = extract_metrics(d['piezo1'])
        m2 = extract_metrics(d['piezo2'])
        physio_metrics.append({
            'name': d['name'],
            'P1_iPiezo': m1['iPiezo_peak'],
            'P2_iPiezo': m2['iPiezo_peak'],
            'P1_iCa': m1['iCa_max'],
            'P2_iCa': m2['iCa_max'],
            'P1_iNa': m1['iNa_max'],
            'P2_iNa': m2['iNa_max'],
            'P1_iK': m1['iK_min'],
            'P2_iK': m2['iK_min'],
            'P1_Po': m1['Po_max'],
            'P2_Po': m2['Po_max'],
            'P1_dV': m1['delta_V'],
            'P2_dV': m2['delta_V'],
        })
    
    patho_metrics = []
    for d in patho_data:
        m1 = extract_metrics(d['piezo1'])
        m2 = extract_metrics(d['piezo2'])
        patho_metrics.append({
            'name': d['name'],
            'P1_iPiezo': m1['iPiezo_peak'],
            'P2_iPiezo': m2['iPiezo_peak'],
            'P1_iCa': m1['iCa_max'],
            'P2_iCa': m2['iCa_max'],
            'P1_iNa': m1['iNa_max'],
            'P2_iNa': m2['iNa_max'],
            'P1_iK': m1['iK_min'],
            'P2_iK': m2['iK_min'],
            'P1_Po': m1['Po_max'],
            'P2_Po': m2['Po_max'],
            'P1_dV': m1['delta_V'],
            'P2_dV': m2['delta_V'],
        })
    
    physio_df = pd.DataFrame(physio_metrics)
    patho_df = pd.DataFrame(patho_metrics)
    
    # =========================================================================
    # Panel A: iPiezo Peak - Piezo1 vs Piezo2
    # =========================================================================
    ax_a = fig.add_subplot(gs[0, 0])
    
    # Physiology
    ax_a.scatter(np.abs(physio_df['P1_iPiezo']), np.abs(physio_df['P2_iPiezo']), 
                s=100, c=PHYSIO_COLOR, alpha=0.8, edgecolors='white', linewidth=1.5,
                label='Physiology', marker='o')
    
    # Pathology
    ax_a.scatter(np.abs(patho_df['P1_iPiezo']), np.abs(patho_df['P2_iPiezo']), 
                s=100, c=PATHO_COLOR, alpha=0.8, edgecolors='white', linewidth=1.5,
                label='Pathology', marker='s')
    
    # Correlation lines
    if len(physio_df) >= 2:
        r_p, p_p = stats.pearsonr(np.abs(physio_df['P1_iPiezo']), np.abs(physio_df['P2_iPiezo']))
        z = np.polyfit(np.abs(physio_df['P1_iPiezo']), np.abs(physio_df['P2_iPiezo']), 1)
        x_line = np.linspace(0, np.abs(physio_df['P1_iPiezo']).max()*1.1, 100)
        ax_a.plot(x_line, np.polyval(z, x_line), '--', color=PHYSIO_COLOR, alpha=0.5)
    
    if len(patho_df) >= 2:
        r_t, p_t = stats.pearsonr(np.abs(patho_df['P1_iPiezo']), np.abs(patho_df['P2_iPiezo']))
        z = np.polyfit(np.abs(patho_df['P1_iPiezo']), np.abs(patho_df['P2_iPiezo']), 1)
        x_line = np.linspace(0, np.abs(patho_df['P1_iPiezo']).max()*1.1, 100)
        ax_a.plot(x_line, np.polyval(z, x_line), '--', color=PATHO_COLOR, alpha=0.5)
    
    ax_a.set_xlabel('|Piezo1 Peak| (mA/cm²)')
    ax_a.set_ylabel('|Piezo2 Peak| (mA/cm²)')
    ax_a.set_title('iPiezo Correlation')
    ax_a.legend(loc='upper left')
    ax_a.text(-0.15, 1.05, 'A', transform=ax_a.transAxes, fontsize=14, fontweight='bold')
    
    # Add correlation text
    ax_a.text(0.95, 0.15, f'Physio: r={r_p:.2f}', transform=ax_a.transAxes, 
             fontsize=8, ha='right', color=PHYSIO_COLOR)
    ax_a.text(0.95, 0.05, f'Patho: r={r_t:.2f}', transform=ax_a.transAxes, 
             fontsize=8, ha='right', color=PATHO_COLOR)
    
    # =========================================================================
    # Panel B: iCa - Piezo1 vs Piezo2
    # =========================================================================
    ax_b = fig.add_subplot(gs[0, 1])
    
    ax_b.scatter(physio_df['P1_iCa'], physio_df['P2_iCa'], 
                s=100, c=PHYSIO_COLOR, alpha=0.8, edgecolors='white', linewidth=1.5,
                label='Physiology', marker='o')
    ax_b.scatter(patho_df['P1_iCa'], patho_df['P2_iCa'], 
                s=100, c=PATHO_COLOR, alpha=0.8, edgecolors='white', linewidth=1.5,
                label='Pathology', marker='s')
    
    ax_b.set_xlabel('Piezo1 iCa max (mA/cm²)')
    ax_b.set_ylabel('Piezo2 iCa max (mA/cm²)')
    ax_b.set_title('Calcium Current')
    ax_b.text(-0.15, 1.05, 'B', transform=ax_b.transAxes, fontsize=14, fontweight='bold')
    
    # =========================================================================
    # Panel C: ΔV - Piezo1 vs Piezo2
    # =========================================================================
    ax_c = fig.add_subplot(gs[0, 2])
    
    ax_c.scatter(physio_df['P1_dV'], physio_df['P2_dV'], 
                s=100, c=PHYSIO_COLOR, alpha=0.8, edgecolors='white', linewidth=1.5,
                label='Physiology', marker='o')
    ax_c.scatter(patho_df['P1_dV'], patho_df['P2_dV'], 
                s=100, c=PATHO_COLOR, alpha=0.8, edgecolors='white', linewidth=1.5,
                label='Pathology', marker='s')
    
    ax_c.set_xlabel('Piezo1 ΔV (mV)')
    ax_c.set_ylabel('Piezo2 ΔV (mV)')
    ax_c.set_title('Voltage Change')
    ax_c.text(-0.15, 1.05, 'C', transform=ax_c.transAxes, fontsize=14, fontweight='bold')
    
    # =========================================================================
    # Panel D: Bar plot - Piezo1/Piezo2 Ratio by Condition
    # =========================================================================
    ax_d = fig.add_subplot(gs[1, 0])
    
    physio_ratio = np.abs(physio_df['P1_iPiezo']) / np.abs(physio_df['P2_iPiezo'])
    patho_ratio = np.abs(patho_df['P1_iPiezo']) / np.abs(patho_df['P2_iPiezo'])
    
    x = [0, 1]
    means = [physio_ratio.mean(), patho_ratio.mean()]
    stds = [physio_ratio.std(), patho_ratio.std()]
    
    bars = ax_d.bar(x, means, yerr=stds, color=[PHYSIO_COLOR, PATHO_COLOR], 
                   capsize=5, alpha=0.8, edgecolor='black', linewidth=0.5)
    
    # Individual points
    ax_d.scatter(np.zeros(len(physio_ratio)) + np.random.normal(0, 0.05, len(physio_ratio)), 
                physio_ratio, color='black', s=40, alpha=0.6, zorder=5)
    ax_d.scatter(np.ones(len(patho_ratio)) + np.random.normal(0, 0.05, len(patho_ratio)), 
                patho_ratio, color='black', s=40, alpha=0.6, zorder=5)
    
    ax_d.axhline(y=1, color='gray', linestyle='--', alpha=0.5)
    ax_d.set_xticks(x)
    ax_d.set_xticklabels(['Physiology', 'Pathology'])
    ax_d.set_ylabel('Piezo1/Piezo2 Ratio')
    ax_d.set_title('Current Ratio')
    ax_d.text(-0.15, 1.05, 'D', transform=ax_d.transAxes, fontsize=14, fontweight='bold')
    
    # Statistical test
    if len(physio_ratio) >= 2 and len(patho_ratio) >= 2:
        t_stat, p_val = stats.ttest_ind(physio_ratio, patho_ratio)
        sig = '***' if p_val < 0.001 else '**' if p_val < 0.01 else '*' if p_val < 0.05 else 'ns'
        ax_d.text(0.5, 0.95, f'p={p_val:.3f} ({sig})', transform=ax_d.transAxes, 
                 ha='center', fontsize=9)
    
    # =========================================================================
    # Panel E: Grouped bar - Peak Currents
    # =========================================================================
    ax_e = fig.add_subplot(gs[1, 1])
    
    x = np.arange(2)
    width = 0.35
    
    p1_means = [np.abs(physio_df['P1_iPiezo']).mean(), np.abs(patho_df['P1_iPiezo']).mean()]
    p1_stds = [np.abs(physio_df['P1_iPiezo']).std(), np.abs(patho_df['P1_iPiezo']).std()]
    p2_means = [np.abs(physio_df['P2_iPiezo']).mean(), np.abs(patho_df['P2_iPiezo']).mean()]
    p2_stds = [np.abs(physio_df['P2_iPiezo']).std(), np.abs(patho_df['P2_iPiezo']).std()]
    
    bars1 = ax_e.bar(x - width/2, p1_means, width, yerr=p1_stds, label='Piezo1',
                    color='#1b7837', capsize=3, alpha=0.8, edgecolor='black', linewidth=0.5)
    bars2 = ax_e.bar(x + width/2, p2_means, width, yerr=p2_stds, label='Piezo2',
                    color='#762a83', capsize=3, alpha=0.8, edgecolor='black', linewidth=0.5)
    
    ax_e.set_xticks(x)
    ax_e.set_xticklabels(['Physiology', 'Pathology'])
    ax_e.set_ylabel('|Peak Current| (mA/cm²)')
    ax_e.set_title('Peak Currents by Condition')
    ax_e.legend(loc='upper right')
    ax_e.text(-0.15, 1.05, 'E', transform=ax_e.transAxes, fontsize=14, fontweight='bold')
    
    # =========================================================================
    # Panel F: Po comparison
    # =========================================================================
    ax_f = fig.add_subplot(gs[1, 2])
    
    p1_po = [physio_df['P1_Po'].mean(), patho_df['P1_Po'].mean()]
    p1_po_std = [physio_df['P1_Po'].std(), patho_df['P1_Po'].std()]
    p2_po = [physio_df['P2_Po'].mean(), patho_df['P2_Po'].mean()]
    p2_po_std = [physio_df['P2_Po'].std(), patho_df['P2_Po'].std()]
    
    bars1 = ax_f.bar(x - width/2, p1_po, width, yerr=p1_po_std, label='Piezo1',
                    color='#1b7837', capsize=3, alpha=0.8, edgecolor='black', linewidth=0.5)
    bars2 = ax_f.bar(x + width/2, p2_po, width, yerr=p2_po_std, label='Piezo2',
                    color='#762a83', capsize=3, alpha=0.8, edgecolor='black', linewidth=0.5)
    
    ax_f.set_xticks(x)
    ax_f.set_xticklabels(['Physiology', 'Pathology'])
    ax_f.set_ylabel('Maximum Po')
    ax_f.set_title('Open Probability')
    ax_f.legend(loc='lower right')
    ax_f.text(-0.15, 1.05, 'F', transform=ax_f.transAxes, fontsize=14, fontweight='bold')
    
    # =========================================================================
    # Panel G: Time traces overlay - Physiology
    # =========================================================================
    ax_g = fig.add_subplot(gs[2, 0])
    
    for d in physio_data:
        ax_g.plot(d['piezo1']['t'], d['piezo1']['ipiezo'], color='#1b7837', 
                 alpha=0.7, linewidth=1.2, label='Piezo1' if d == physio_data[0] else '')
        ax_g.plot(d['piezo2']['t'], d['piezo2']['ipiezo'], color='#762a83', 
                 alpha=0.7, linewidth=1.2, label='Piezo2' if d == physio_data[0] else '')
    
    ax_g.set_xlabel('Time (ms)')
    ax_g.set_ylabel('iPiezo (mA/cm²)')
    ax_g.set_title('Physiology: Current Traces')
    ax_g.legend(loc='best')
    ax_g.text(-0.15, 1.05, 'G', transform=ax_g.transAxes, fontsize=14, fontweight='bold')
    
    # =========================================================================
    # Panel H: Time traces overlay - Pathology
    # =========================================================================
    ax_h = fig.add_subplot(gs[2, 1])
    
    for d in patho_data:
        ax_h.plot(d['piezo1']['t'], d['piezo1']['ipiezo'], color='#1b7837', 
                 alpha=0.7, linewidth=1.2, label='Piezo1' if d == patho_data[0] else '')
        ax_h.plot(d['piezo2']['t'], d['piezo2']['ipiezo'], color='#762a83', 
                 alpha=0.7, linewidth=1.2, label='Piezo2' if d == patho_data[0] else '')
    
    ax_h.set_xlabel('Time (ms)')
    ax_h.set_ylabel('iPiezo (mA/cm²)')
    ax_h.set_title('Pathology: Current Traces')
    ax_h.legend(loc='best')
    ax_h.text(-0.15, 1.05, 'H', transform=ax_h.transAxes, fontsize=14, fontweight='bold')
    
    # =========================================================================
    # Panel I: Summary heatmap
    # =========================================================================
    ax_i = fig.add_subplot(gs[2, 2])
    
    # Create summary matrix
    summary_data = np.array([
        [np.abs(physio_df['P1_iPiezo']).mean(), np.abs(physio_df['P2_iPiezo']).mean()],
        [np.abs(patho_df['P1_iPiezo']).mean(), np.abs(patho_df['P2_iPiezo']).mean()]
    ])
    
    im = ax_i.imshow(summary_data, cmap='YlOrRd', aspect='auto')
    ax_i.set_xticks([0, 1])
    ax_i.set_xticklabels(['Piezo1', 'Piezo2'])
    ax_i.set_yticks([0, 1])
    ax_i.set_yticklabels(['Physiology', 'Pathology'])
    ax_i.set_title('Mean |iPiezo| (mA/cm²)')
    
    # Add values
    for i in range(2):
        for j in range(2):
            text = ax_i.text(j, i, f'{summary_data[i, j]:.3f}',
                           ha='center', va='center', fontsize=10, fontweight='bold',
                           color='white' if summary_data[i, j] > summary_data.max()/2 else 'black')
    
    plt.colorbar(im, ax=ax_i, shrink=0.8)
    ax_i.text(-0.15, 1.05, 'I', transform=ax_i.transAxes, fontsize=14, fontweight='bold')
    
    plt.suptitle('Piezo1 vs Piezo2: Physiology vs Pathology Comparison', 
                fontsize=14, fontweight='bold', y=0.98)
    
    save_path = output_dir / 'Figure_Piezo1_Piezo2_by_Condition.png'
    plt.savefig(save_path, dpi=300, bbox_inches='tight', facecolor='white')
    plt.savefig(output_dir / 'Figure_Piezo1_Piezo2_by_Condition.pdf', bbox_inches='tight')
    plt.close()
    
    print(f"✓ Saved: {save_path.name}")
    
    # Save statistics
    all_stats = []
    for i, row in physio_df.iterrows():
        all_stats.append({**row, 'Condition': 'Physiology', 
                         'P1_P2_ratio': np.abs(row['P1_iPiezo'])/np.abs(row['P2_iPiezo'])})
    for i, row in patho_df.iterrows():
        all_stats.append({**row, 'Condition': 'Pathology',
                         'P1_P2_ratio': np.abs(row['P1_iPiezo'])/np.abs(row['P2_iPiezo'])})
    
    stats_df = pd.DataFrame(all_stats)
    stats_df.to_csv(output_dir / 'Piezo1_Piezo2_by_condition_stats.csv', index=False)
    print("✓ Saved: Piezo1_Piezo2_by_condition_stats.csv")
    
    return physio_df, patho_df

# =============================================================================
# CORRELATION MATRIX BY CONDITION
# =============================================================================

def create_correlation_by_condition(physio_data, patho_data, output_dir):
    """Create correlation matrices for each condition."""
    
    fig, axes = plt.subplots(1, 2, figsize=(12, 5))
    
    # Physiology correlations
    physio_corr = []
    for d in physio_data:
        physio_corr.append({
            'P1_iPiezo': d['piezo1']['ipiezo'].min(),
            'P2_iPiezo': d['piezo2']['ipiezo'].min(),
            'P1_iCa': d['piezo1']['ica'].max(),
            'P2_iCa': d['piezo2']['ica'].max(),
            'P1_Po': d['piezo1']['Po'].max(),
            'P2_Po': d['piezo2']['Po'].max(),
        })
    
    df_p = pd.DataFrame(physio_corr)
    corr_p = df_p.corr()
    
    im1 = axes[0].imshow(corr_p, cmap='RdBu_r', vmin=-1, vmax=1)
    axes[0].set_xticks(range(len(corr_p.columns)))
    axes[0].set_yticks(range(len(corr_p.columns)))
    axes[0].set_xticklabels(corr_p.columns, rotation=45, ha='right', fontsize=8)
    axes[0].set_yticklabels(corr_p.columns, fontsize=8)
    axes[0].set_title('Physiology\nPiezo1-Piezo2 Correlations', fontsize=11, fontweight='bold')
    
    for i in range(len(corr_p)):
        for j in range(len(corr_p)):
            axes[0].text(j, i, f'{corr_p.iloc[i, j]:.2f}', ha='center', va='center', 
                        fontsize=8, color='white' if abs(corr_p.iloc[i, j]) > 0.5 else 'black')
    
    # Pathology correlations
    patho_corr = []
    for d in patho_data:
        patho_corr.append({
            'P1_iPiezo': d['piezo1']['ipiezo'].min(),
            'P2_iPiezo': d['piezo2']['ipiezo'].min(),
            'P1_iCa': d['piezo1']['ica'].max(),
            'P2_iCa': d['piezo2']['ica'].max(),
            'P1_Po': d['piezo1']['Po'].max(),
            'P2_Po': d['piezo2']['Po'].max(),
        })
    
    df_t = pd.DataFrame(patho_corr)
    corr_t = df_t.corr()
    
    im2 = axes[1].imshow(corr_t, cmap='RdBu_r', vmin=-1, vmax=1)
    axes[1].set_xticks(range(len(corr_t.columns)))
    axes[1].set_yticks(range(len(corr_t.columns)))
    axes[1].set_xticklabels(corr_t.columns, rotation=45, ha='right', fontsize=8)
    axes[1].set_yticklabels(corr_t.columns, fontsize=8)
    axes[1].set_title('Pathology\nPiezo1-Piezo2 Correlations', fontsize=11, fontweight='bold')
    
    for i in range(len(corr_t)):
        for j in range(len(corr_t)):
            axes[1].text(j, i, f'{corr_t.iloc[i, j]:.2f}', ha='center', va='center', 
                        fontsize=8, color='white' if abs(corr_t.iloc[i, j]) > 0.5 else 'black')
    
    fig.colorbar(im2, ax=axes, shrink=0.8, label='Correlation')
    
    plt.tight_layout()
    save_path = output_dir / 'Figure_Correlation_by_Condition.png'
    plt.savefig(save_path, dpi=300, bbox_inches='tight', facecolor='white')
    plt.savefig(output_dir / 'Figure_Correlation_by_Condition.pdf', bbox_inches='tight')
    plt.close()
    
    print(f"✓ Saved: {save_path.name}")

# =============================================================================
# MAIN
# =============================================================================

def main():
    print("=" * 60)
    print("Piezo1 vs Piezo2: Correlation by Condition")
    print("=" * 60)
    
    output_dir = Path("piezo_condition_figures")
    output_dir.mkdir(exist_ok=True)
    
    # Load data
    print("\n[1] Loading Physiology data...")
    physio_data = load_condition_data(BASE_PATH, PIEZO1_PHYSIOLOGY, PIEZO2_PHYSIOLOGY)
    print(f"    Loaded {len(physio_data)} matched pairs")
    
    print("\n[2] Loading Pathology data...")
    patho_data = load_condition_data(BASE_PATH, PIEZO1_PATHOLOGY, PIEZO2_PATHOLOGY)
    print(f"    Loaded {len(patho_data)} matched pairs")
    
    if not physio_data or not patho_data:
        print("Error loading data!")
        return
    
    # Generate figures
    print("\n[3] Creating comparison figure...")
    create_condition_comparison_figure(physio_data, patho_data, output_dir)
    
    print("\n[4] Creating correlation matrices...")
    create_correlation_by_condition(physio_data, patho_data, output_dir)
    
    print("\n" + "=" * 60)
    print(f"Complete! Files saved in: {output_dir}/")
    print("=" * 60)

if __name__ == "__main__":
    main()