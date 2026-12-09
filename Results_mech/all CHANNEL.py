#!/usr/bin/env python3
"""
All Mechanosensitive Channels: Comprehensive Correlation Analysis
===================================================================
Piezo1, Piezo2, TRPA1, TRPV4 - Cross-channel correlations and comparisons.

Physiology: Ohgomori models (homeostatic microglia)
Pathology: Tsirka models (activated/reactive microglia)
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

# Dataset paths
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

# Nature style colors
CHANNEL_COLORS = {
    'Piezo1': '#1b7837',   # Green
    'Piezo2': '#762a83',   # Purple
    'TRPA1': '#e41a1c',    # Red
    'TRPV4': '#377eb8',    # Blue
}

CONDITION_COLORS = {
    'Physiology': '#4daf4a',
    'Pathology': '#984ea3',
}

# Plot settings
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

# =============================================================================
# DATA LOADING
# =============================================================================

def load_dataset(filepath, columns, is_trp=False):
    """Load a single dataset."""
    try:
        if is_trp:
            df = pd.read_csv(filepath, sep=r'\s+', comment='#', header=None, names=columns)
        else:
            df = pd.read_csv(filepath, sep='\t', header=None, names=columns)
        df = df.apply(pd.to_numeric, errors='coerce')
        return df
    except Exception as e:
        return None

def load_all_data(base_path):
    """Load all channel data."""
    data = {}
    
    for channel, config in DATASETS.items():
        data[channel] = {'physio': {}, 'patho': {}}
        is_trp = channel in ['trpa1', 'trpv4']
        
        for name, path in config['physio'].items():
            df = load_dataset(base_path / path, config['columns'], is_trp)
            if df is not None:
                data[channel]['physio'][name] = df
                
        for name, path in config['patho'].items():
            df = load_dataset(base_path / path, config['columns'], is_trp)
            if df is not None:
                data[channel]['patho'][name] = df
    
    return data

def extract_peak_metrics(data):
    """Extract peak metrics for all channels and cells."""
    metrics = []
    
    # Map cell names between datasets
    cell_mapping = {
        'Ohgomori 100.1': 'Ohgomori 100.1',
        'Ohgomori 100.6': 'Ohgomori 100.6',
        'Ohgomori 15': 'Ohgomori 15',
        'Tsirka M23': 'Tsirka M23',
        'Tsirka M30': 'Tsirka M30',
        'Tsirka M32': 'Tsirka M32',
    }
    
    # Physiology cells
    for cell in ['Ohgomori 100.1', 'Ohgomori 100.6', 'Ohgomori 15']:
        row = {'Cell': cell, 'Condition': 'Physiology'}
        
        for channel in ['piezo1', 'piezo2', 'trpa1', 'trpv4']:
            if cell in data[channel]['physio']:
                df = data[channel]['physio'][cell]
                current_col = DATASETS[channel]['current_col']
                
                row[f'{channel}_iPeak'] = np.abs(df[current_col].min())
                row[f'{channel}_iCa'] = df['ica'].max()
                row[f'{channel}_iNa'] = df['ina'].max()
                row[f'{channel}_iK'] = np.abs(df['ik'].min())
                row[f'{channel}_Po'] = df['Po'].max()
                
                # Time to peak
                peak_idx = np.argmin(df[current_col].values)
                row[f'{channel}_TTP'] = df['t'].values[peak_idx]
                
                # AUC
                row[f'{channel}_AUC'] = np.trapz(np.abs(df[current_col].values), df['t'].values)
        
        metrics.append(row)
    
    # Pathology cells
    for cell in ['Tsirka M23', 'Tsirka M30', 'Tsirka M32']:
        row = {'Cell': cell, 'Condition': 'Pathology'}
        
        for channel in ['piezo1', 'piezo2', 'trpa1', 'trpv4']:
            if cell in data[channel]['patho']:
                df = data[channel]['patho'][cell]
                current_col = DATASETS[channel]['current_col']
                
                row[f'{channel}_iPeak'] = np.abs(df[current_col].min())
                row[f'{channel}_iCa'] = df['ica'].max()
                row[f'{channel}_iNa'] = df['ina'].max()
                row[f'{channel}_iK'] = np.abs(df['ik'].min())
                row[f'{channel}_Po'] = df['Po'].max()
                
                peak_idx = np.argmin(df[current_col].values)
                row[f'{channel}_TTP'] = df['t'].values[peak_idx]
                row[f'{channel}_AUC'] = np.trapz(np.abs(df[current_col].values), df['t'].values)
        
        metrics.append(row)
    
    return pd.DataFrame(metrics)

# =============================================================================
# FIGURE 1: All Channels Current Overlay
# =============================================================================

def create_all_channels_overlay(data, output_dir):
    """Create overlay of all channel currents."""
    
    fig = plt.figure(figsize=(10, 8))
    gs = GridSpec(2, 2, figure=fig, hspace=0.35, wspace=0.3)
    
    channels = ['piezo1', 'piezo2', 'trpa1', 'trpv4']
    channel_names = ['Piezo1', 'Piezo2', 'TRPA1', 'TRPV4']
    
    # =========================================================================
    # Panel A: All channels - Physiology
    # =========================================================================
    ax_a = fig.add_subplot(gs[0, 0])
    
    for channel, name in zip(channels, channel_names):
        for cell, df in data[channel]['physio'].items():
            current_col = DATASETS[channel]['current_col']
            ax_a.plot(df['t'], df[current_col], color=CHANNEL_COLORS[name], 
                     alpha=0.7, linewidth=1.2)
    
    ax_a.set_xlabel('Time (ms)')
    ax_a.set_ylabel('Channel Current (mA/cm²)')
    ax_a.set_title('Physiology: All Channels')
    ax_a.text(-0.12, 1.05, 'A', transform=ax_a.transAxes, fontsize=12, fontweight='bold')
    
    legend_handles = [Line2D([0], [0], color=c, linewidth=2, label=n) 
                     for n, c in CHANNEL_COLORS.items()]
    ax_a.legend(handles=legend_handles, loc='lower right')
    
    # =========================================================================
    # Panel B: All channels - Pathology
    # =========================================================================
    ax_b = fig.add_subplot(gs[0, 1])
    
    for channel, name in zip(channels, channel_names):
        for cell, df in data[channel]['patho'].items():
            current_col = DATASETS[channel]['current_col']
            ax_b.plot(df['t'], df[current_col], color=CHANNEL_COLORS[name], 
                     alpha=0.7, linewidth=1.2)
    
    ax_b.set_xlabel('Time (ms)')
    ax_b.set_ylabel('Channel Current (mA/cm²)')
    ax_b.set_title('Pathology: All Channels')
    ax_b.text(-0.12, 1.05, 'B', transform=ax_b.transAxes, fontsize=12, fontweight='bold')
    
    # =========================================================================
    # Panel C: Open Probability comparison
    # =========================================================================
    ax_c = fig.add_subplot(gs[1, 0])
    
    for channel, name in zip(channels, channel_names):
        for cell, df in data[channel]['physio'].items():
            ax_c.plot(df['t'], df['Po'], color=CHANNEL_COLORS[name], 
                     alpha=0.7, linewidth=1.2)
    
    ax_c.set_xlabel('Time (ms)')
    ax_c.set_ylabel('Open Probability ($P_o$)')
    ax_c.set_title('Physiology: Channel Gating')
    ax_c.set_ylim(0, 1.1)
    ax_c.text(-0.12, 1.05, 'C', transform=ax_c.transAxes, fontsize=12, fontweight='bold')
    
    # =========================================================================
    # Panel D: Peak current bar comparison
    # =========================================================================
    ax_d = fig.add_subplot(gs[1, 1])
    
    x = np.arange(4)
    width = 0.35
    
    physio_peaks = []
    patho_peaks = []
    physio_stds = []
    patho_stds = []
    
    for channel in channels:
        current_col = DATASETS[channel]['current_col']
        
        p_peaks = [np.abs(df[current_col].min()) for df in data[channel]['physio'].values()]
        t_peaks = [np.abs(df[current_col].min()) for df in data[channel]['patho'].values()]
        
        physio_peaks.append(np.mean(p_peaks))
        patho_peaks.append(np.mean(t_peaks))
        physio_stds.append(np.std(p_peaks))
        patho_stds.append(np.std(t_peaks))
    
    bars1 = ax_d.bar(x - width/2, physio_peaks, width, yerr=physio_stds,
                    label='Physiology', color=CONDITION_COLORS['Physiology'], 
                    alpha=0.8, capsize=3)
    bars2 = ax_d.bar(x + width/2, patho_peaks, width, yerr=patho_stds,
                    label='Pathology', color=CONDITION_COLORS['Pathology'], 
                    alpha=0.8, capsize=3)
    
    ax_d.set_xticks(x)
    ax_d.set_xticklabels(channel_names)
    ax_d.set_ylabel('|Peak Current| (mA/cm²)')
    ax_d.set_title('Peak Current: Physiology vs Pathology')
    ax_d.legend()
    ax_d.text(-0.12, 1.05, 'D', transform=ax_d.transAxes, fontsize=12, fontweight='bold')
    
    plt.suptitle('All Mechanosensitive Channels: Overview', fontsize=12, fontweight='bold', y=0.98)
    
    save_path = output_dir / 'Figure_All_Channels_Overview.png'
    plt.savefig(save_path, dpi=300, bbox_inches='tight', facecolor='white')
    plt.close()
    
    print(f"✓ Saved: {save_path.name}")

# =============================================================================
# FIGURE 2: Cross-Channel Correlation Matrix
# =============================================================================

def create_correlation_matrix(metrics_df, output_dir):
    """Create correlation matrices for peak currents."""
    
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.5))
    
    # Select iPeak columns
    peak_cols = [col for col in metrics_df.columns if '_iPeak' in col]
    
    # Rename columns for display
    col_rename = {
        'piezo1_iPeak': 'Piezo1',
        'piezo2_iPeak': 'Piezo2',
        'trpa1_iPeak': 'TRPA1',
        'trpv4_iPeak': 'TRPV4',
    }
    
    # =========================================================================
    # Panel A: All cells correlation
    # =========================================================================
    corr_all = metrics_df[peak_cols].corr()
    corr_all.index = [col_rename[c] for c in corr_all.index]
    corr_all.columns = [col_rename[c] for c in corr_all.columns]
    
    im1 = axes[0].imshow(corr_all, cmap='RdBu_r', vmin=-1, vmax=1)
    axes[0].set_xticks(range(4))
    axes[0].set_yticks(range(4))
    axes[0].set_xticklabels(corr_all.columns, rotation=45, ha='right')
    axes[0].set_yticklabels(corr_all.index)
    axes[0].set_title('All Cells\n(n=6)', fontweight='bold')
    
    for i in range(4):
        for j in range(4):
            val = corr_all.iloc[i, j]
            color = 'white' if abs(val) > 0.5 else 'black'
            axes[0].text(j, i, f'{val:.2f}', ha='center', va='center', 
                        fontsize=9, color=color, fontweight='bold')
    
    axes[0].text(-0.2, 1.1, 'A', transform=axes[0].transAxes, fontsize=12, fontweight='bold')
    
    # =========================================================================
    # Panel B: Physiology correlation
    # =========================================================================
    physio_df = metrics_df[metrics_df['Condition'] == 'Physiology'][peak_cols]
    corr_physio = physio_df.corr()
    corr_physio.index = [col_rename[c] for c in corr_physio.index]
    corr_physio.columns = [col_rename[c] for c in corr_physio.columns]
    
    im2 = axes[1].imshow(corr_physio, cmap='RdBu_r', vmin=-1, vmax=1)
    axes[1].set_xticks(range(4))
    axes[1].set_yticks(range(4))
    axes[1].set_xticklabels(corr_physio.columns, rotation=45, ha='right')
    axes[1].set_yticklabels(corr_physio.index)
    axes[1].set_title('Physiology\n(n=3)', fontweight='bold')
    
    for i in range(4):
        for j in range(4):
            val = corr_physio.iloc[i, j]
            color = 'white' if abs(val) > 0.5 else 'black'
            axes[1].text(j, i, f'{val:.2f}', ha='center', va='center', 
                        fontsize=9, color=color, fontweight='bold')
    
    axes[1].text(-0.2, 1.1, 'B', transform=axes[1].transAxes, fontsize=12, fontweight='bold')
    
    # =========================================================================
    # Panel C: Pathology correlation
    # =========================================================================
    patho_df = metrics_df[metrics_df['Condition'] == 'Pathology'][peak_cols]
    corr_patho = patho_df.corr()
    corr_patho.index = [col_rename[c] for c in corr_patho.index]
    corr_patho.columns = [col_rename[c] for c in corr_patho.columns]
    
    im3 = axes[2].imshow(corr_patho, cmap='RdBu_r', vmin=-1, vmax=1)
    axes[2].set_xticks(range(4))
    axes[2].set_yticks(range(4))
    axes[2].set_xticklabels(corr_patho.columns, rotation=45, ha='right')
    axes[2].set_yticklabels(corr_patho.index)
    axes[2].set_title('Pathology\n(n=3)', fontweight='bold')
    
    for i in range(4):
        for j in range(4):
            val = corr_patho.iloc[i, j]
            color = 'white' if abs(val) > 0.5 else 'black'
            axes[2].text(j, i, f'{val:.2f}', ha='center', va='center', 
                        fontsize=9, color=color, fontweight='bold')
    
    axes[2].text(-0.2, 1.1, 'C', transform=axes[2].transAxes, fontsize=12, fontweight='bold')
    
    # Colorbar
    fig.colorbar(im3, ax=axes, shrink=0.8, label='Pearson r')
    
    plt.suptitle('Cross-Channel Peak Current Correlations', fontsize=12, fontweight='bold')
    plt.tight_layout()
    
    save_path = output_dir / 'Figure_CrossChannel_Correlations.png'
    plt.savefig(save_path, dpi=300, bbox_inches='tight', facecolor='white')
    plt.close()
    
    print(f"✓ Saved: {save_path.name}")
    
    return corr_all, corr_physio, corr_patho

# =============================================================================
# FIGURE 3: Scatter Plot Matrix
# =============================================================================

def create_scatter_matrix(metrics_df, output_dir):
    """Create scatter plot matrix for all channel pairs."""
    
    fig, axes = plt.subplots(4, 4, figsize=(12, 12))
    
    channels = ['piezo1', 'piezo2', 'trpa1', 'trpv4']
    channel_names = ['Piezo1', 'Piezo2', 'TRPA1', 'TRPV4']
    
    for i, (ch1, name1) in enumerate(zip(channels, channel_names)):
        for j, (ch2, name2) in enumerate(zip(channels, channel_names)):
            ax = axes[i, j]
            
            if i == j:
                # Diagonal: histogram
                physio_vals = metrics_df[metrics_df['Condition'] == 'Physiology'][f'{ch1}_iPeak']
                patho_vals = metrics_df[metrics_df['Condition'] == 'Pathology'][f'{ch1}_iPeak']
                
                ax.hist(physio_vals, bins=5, alpha=0.6, color=CONDITION_COLORS['Physiology'], label='Physio')
                ax.hist(patho_vals, bins=5, alpha=0.6, color=CONDITION_COLORS['Pathology'], label='Patho')
                ax.set_ylabel('Count')
                
                if i == 0:
                    ax.legend(fontsize=6)
            else:
                # Off-diagonal: scatter
                for cond, color in CONDITION_COLORS.items():
                    subset = metrics_df[metrics_df['Condition'] == cond]
                    ax.scatter(subset[f'{ch2}_iPeak'], subset[f'{ch1}_iPeak'], 
                              c=color, s=50, alpha=0.8, edgecolors='white', linewidth=0.5)
                
                # Add correlation line
                x = metrics_df[f'{ch2}_iPeak'].values
                y = metrics_df[f'{ch1}_iPeak'].values
                
                valid = ~(np.isnan(x) | np.isnan(y))
                if valid.sum() >= 3:
                    r, p = stats.pearsonr(x[valid], y[valid])
                    ax.text(0.05, 0.95, f'r={r:.2f}', transform=ax.transAxes, 
                           fontsize=7, va='top',
                           color='green' if p < 0.05 else 'gray',
                           fontweight='bold' if p < 0.05 else 'normal')
            
            # Labels
            if i == 3:
                ax.set_xlabel(f'{name2}\n(mA/cm²)', fontsize=8)
            if j == 0:
                ax.set_ylabel(f'{name1}\n(mA/cm²)', fontsize=8)
    
    plt.suptitle('Cross-Channel Scatter Matrix', fontsize=12, fontweight='bold', y=1.01)
    plt.tight_layout()
    
    save_path = output_dir / 'Figure_Scatter_Matrix.png'
    plt.savefig(save_path, dpi=300, bbox_inches='tight', facecolor='white')
    plt.close()
    
    print(f"✓ Saved: {save_path.name}")

# =============================================================================
# FIGURE 4: Comprehensive Metrics Heatmap
# =============================================================================

def create_comprehensive_heatmap(metrics_df, output_dir):
    """Create comprehensive heatmap of all metrics."""
    
    fig, axes = plt.subplots(1, 2, figsize=(14, 8))
    
    # Prepare data for physiology
    physio_df = metrics_df[metrics_df['Condition'] == 'Physiology'].copy()
    patho_df = metrics_df[metrics_df['Condition'] == 'Pathology'].copy()
    
    # Select numeric columns
    numeric_cols = [col for col in metrics_df.columns if col not in ['Cell', 'Condition']]
    
    # =========================================================================
    # Panel A: Physiology heatmap (normalized)
    # =========================================================================
    physio_data = physio_df[numeric_cols].copy()
    physio_data.index = physio_df['Cell'].values
    
    # Normalize each column
    physio_norm = (physio_data - physio_data.min()) / (physio_data.max() - physio_data.min() + 1e-10)
    
    im1 = axes[0].imshow(physio_norm.T, cmap='YlOrRd', aspect='auto')
    axes[0].set_xticks(range(len(physio_norm)))
    axes[0].set_xticklabels(physio_norm.index, rotation=45, ha='right', fontsize=8)
    axes[0].set_yticks(range(len(numeric_cols)))
    axes[0].set_yticklabels([c.replace('_', '\n') for c in numeric_cols], fontsize=6)
    axes[0].set_title('Physiology\n(Normalized)', fontweight='bold')
    axes[0].text(-0.1, 1.02, 'A', transform=axes[0].transAxes, fontsize=12, fontweight='bold')
    
    # =========================================================================
    # Panel B: Pathology heatmap (normalized)
    # =========================================================================
    patho_data = patho_df[numeric_cols].copy()
    patho_data.index = patho_df['Cell'].values
    
    patho_norm = (patho_data - patho_data.min()) / (patho_data.max() - patho_data.min() + 1e-10)
    
    im2 = axes[1].imshow(patho_norm.T, cmap='YlOrRd', aspect='auto')
    axes[1].set_xticks(range(len(patho_norm)))
    axes[1].set_xticklabels(patho_norm.index, rotation=45, ha='right', fontsize=8)
    axes[1].set_yticks(range(len(numeric_cols)))
    axes[1].set_yticklabels([c.replace('_', '\n') for c in numeric_cols], fontsize=6)
    axes[1].set_title('Pathology\n(Normalized)', fontweight='bold')
    axes[1].text(-0.1, 1.02, 'B', transform=axes[1].transAxes, fontsize=12, fontweight='bold')
    
    fig.colorbar(im2, ax=axes, shrink=0.5, label='Normalized Value')
    
    plt.suptitle('All Channels: Comprehensive Metrics by Cell', fontsize=12, fontweight='bold')
    plt.tight_layout()
    
    save_path = output_dir / 'Figure_Comprehensive_Heatmap.png'
    plt.savefig(save_path, dpi=300, bbox_inches='tight', facecolor='white')
    plt.close()
    
    print(f"✓ Saved: {save_path.name}")

# =============================================================================
# FIGURE 5: Channel Ratios Analysis
# =============================================================================

def create_ratio_analysis(metrics_df, output_dir):
    """Analyze channel current ratios."""
    
    fig = plt.figure(figsize=(12, 8))
    gs = GridSpec(2, 3, figure=fig, hspace=0.4, wspace=0.35)
    
    # Compute ratios
    metrics_df = metrics_df.copy()
    metrics_df['TRPV4_TRPA1_ratio'] = metrics_df['trpv4_iPeak'] / (metrics_df['trpa1_iPeak'] + 0.001)
    metrics_df['Piezo1_Piezo2_ratio'] = metrics_df['piezo1_iPeak'] / (metrics_df['piezo2_iPeak'] + 0.001)
    metrics_df['TRP_Piezo_ratio'] = (metrics_df['trpa1_iPeak'] + metrics_df['trpv4_iPeak']) / \
                                    (metrics_df['piezo1_iPeak'] + metrics_df['piezo2_iPeak'] + 0.001)
    
    # =========================================================================
    # Panel A: TRPV4/TRPA1 ratio
    # =========================================================================
    ax_a = fig.add_subplot(gs[0, 0])
    
    physio_ratio = metrics_df[metrics_df['Condition'] == 'Physiology']['TRPV4_TRPA1_ratio']
    patho_ratio = metrics_df[metrics_df['Condition'] == 'Pathology']['TRPV4_TRPA1_ratio']
    
    bp = ax_a.boxplot([physio_ratio, patho_ratio], labels=['Physiology', 'Pathology'], patch_artist=True)
    bp['boxes'][0].set_facecolor(CONDITION_COLORS['Physiology'])
    bp['boxes'][1].set_facecolor(CONDITION_COLORS['Pathology'])
    for box in bp['boxes']:
        box.set_alpha(0.7)
    
    ax_a.axhline(y=1, color='gray', linestyle='--', alpha=0.5)
    ax_a.set_ylabel('TRPV4/TRPA1 Ratio')
    ax_a.set_title('TRP Channel Balance')
    ax_a.text(-0.15, 1.05, 'A', transform=ax_a.transAxes, fontsize=12, fontweight='bold')
    
    # =========================================================================
    # Panel B: Piezo1/Piezo2 ratio
    # =========================================================================
    ax_b = fig.add_subplot(gs[0, 1])
    
    physio_ratio = metrics_df[metrics_df['Condition'] == 'Physiology']['Piezo1_Piezo2_ratio']
    patho_ratio = metrics_df[metrics_df['Condition'] == 'Pathology']['Piezo1_Piezo2_ratio']
    
    bp = ax_b.boxplot([physio_ratio, patho_ratio], labels=['Physiology', 'Pathology'], patch_artist=True)
    bp['boxes'][0].set_facecolor(CONDITION_COLORS['Physiology'])
    bp['boxes'][1].set_facecolor(CONDITION_COLORS['Pathology'])
    for box in bp['boxes']:
        box.set_alpha(0.7)
    
    ax_b.axhline(y=1, color='gray', linestyle='--', alpha=0.5)
    ax_b.set_ylabel('Piezo1/Piezo2 Ratio')
    ax_b.set_title('Piezo Channel Balance')
    ax_b.text(-0.15, 1.05, 'B', transform=ax_b.transAxes, fontsize=12, fontweight='bold')
    
    # =========================================================================
    # Panel C: TRP/Piezo ratio
    # =========================================================================
    ax_c = fig.add_subplot(gs[0, 2])
    
    physio_ratio = metrics_df[metrics_df['Condition'] == 'Physiology']['TRP_Piezo_ratio']
    patho_ratio = metrics_df[metrics_df['Condition'] == 'Pathology']['TRP_Piezo_ratio']
    
    bp = ax_c.boxplot([physio_ratio, patho_ratio], labels=['Physiology', 'Pathology'], patch_artist=True)
    bp['boxes'][0].set_facecolor(CONDITION_COLORS['Physiology'])
    bp['boxes'][1].set_facecolor(CONDITION_COLORS['Pathology'])
    for box in bp['boxes']:
        box.set_alpha(0.7)
    
    ax_c.axhline(y=1, color='gray', linestyle='--', alpha=0.5)
    ax_c.set_ylabel('(TRPA1+TRPV4)/(Piezo1+Piezo2)')
    ax_c.set_title('TRP vs Piezo Balance')
    ax_c.text(-0.15, 1.05, 'C', transform=ax_c.transAxes, fontsize=12, fontweight='bold')
    
    # =========================================================================
    # Panel D: Stacked bar - relative contribution
    # =========================================================================
    ax_d = fig.add_subplot(gs[1, 0])
    
    channels = ['piezo1', 'piezo2', 'trpa1', 'trpv4']
    channel_names = ['Piezo1', 'Piezo2', 'TRPA1', 'TRPV4']
    
    for idx, cond in enumerate(['Physiology', 'Pathology']):
        subset = metrics_df[metrics_df['Condition'] == cond]
        total = sum([subset[f'{ch}_iPeak'].mean() for ch in channels])
        
        bottom = 0
        for ch, name in zip(channels, channel_names):
            pct = subset[f'{ch}_iPeak'].mean() / total * 100
            ax_d.bar(idx, pct, bottom=bottom, color=CHANNEL_COLORS[name], 
                    edgecolor='white', linewidth=0.5)
            if pct > 5:
                ax_d.text(idx, bottom + pct/2, f'{pct:.0f}%', ha='center', va='center', 
                         fontsize=7, color='white', fontweight='bold')
            bottom += pct
    
    ax_d.set_xticks([0, 1])
    ax_d.set_xticklabels(['Physiology', 'Pathology'])
    ax_d.set_ylabel('Relative Contribution (%)')
    ax_d.set_title('Channel Contribution')
    ax_d.set_ylim(0, 100)
    ax_d.text(-0.15, 1.05, 'D', transform=ax_d.transAxes, fontsize=12, fontweight='bold')
    
    # Legend
    legend_handles = [mpatches.Patch(color=c, label=n) for n, c in CHANNEL_COLORS.items()]
    ax_d.legend(handles=legend_handles, loc='upper right', fontsize=7)
    
    # =========================================================================
    # Panel E: Correlation change (Physiology vs Pathology)
    # =========================================================================
    ax_e = fig.add_subplot(gs[1, 1])
    
    # Compute correlation changes
    peak_cols = [f'{ch}_iPeak' for ch in channels]
    
    physio_corr = metrics_df[metrics_df['Condition'] == 'Physiology'][peak_cols].corr()
    patho_corr = metrics_df[metrics_df['Condition'] == 'Pathology'][peak_cols].corr()
    
    # Get upper triangle correlations
    pairs = []
    physio_r = []
    patho_r = []
    
    for i in range(4):
        for j in range(i+1, 4):
            pairs.append(f'{channel_names[i]}-{channel_names[j]}')
            physio_r.append(physio_corr.iloc[i, j])
            patho_r.append(patho_corr.iloc[i, j])
    
    x = np.arange(len(pairs))
    width = 0.35
    
    ax_e.bar(x - width/2, physio_r, width, label='Physiology', 
            color=CONDITION_COLORS['Physiology'], alpha=0.8)
    ax_e.bar(x + width/2, patho_r, width, label='Pathology', 
            color=CONDITION_COLORS['Pathology'], alpha=0.8)
    
    ax_e.set_xticks(x)
    ax_e.set_xticklabels(pairs, rotation=45, ha='right', fontsize=7)
    ax_e.set_ylabel('Correlation (r)')
    ax_e.set_title('Pairwise Correlations')
    ax_e.axhline(y=0, color='gray', linestyle='-', alpha=0.3)
    ax_e.legend()
    ax_e.text(-0.15, 1.05, 'E', transform=ax_e.transAxes, fontsize=12, fontweight='bold')
    
    # =========================================================================
    # Panel F: Summary statistics table
    # =========================================================================
    ax_f = fig.add_subplot(gs[1, 2])
    ax_f.axis('off')
    
    # Compute summary
    summary_data = []
    for ch, name in zip(channels, channel_names):
        physio_mean = metrics_df[metrics_df['Condition'] == 'Physiology'][f'{ch}_iPeak'].mean()
        patho_mean = metrics_df[metrics_df['Condition'] == 'Pathology'][f'{ch}_iPeak'].mean()
        change = (patho_mean - physio_mean) / physio_mean * 100
        summary_data.append([name, f'{physio_mean:.2f}', f'{patho_mean:.2f}', f'{change:+.0f}%'])
    
    table_data = [['Channel', 'Physio', 'Patho', 'Change']] + summary_data
    
    table = ax_f.table(cellText=table_data, loc='center', cellLoc='center')
    table.auto_set_font_size(False)
    table.set_fontsize(9)
    table.scale(1.2, 1.5)
    
    # Color header
    for i in range(4):
        table[(0, i)].set_facecolor('#f0f0f0')
        table[(0, i)].set_text_props(fontweight='bold')
    
    ax_f.set_title('Peak Current Summary\n(mA/cm²)', fontsize=10, fontweight='bold', pad=20)
    ax_f.text(-0.05, 1.05, 'F', transform=ax_f.transAxes, fontsize=12, fontweight='bold')
    
    plt.suptitle('Mechanosensitive Channel Ratios & Balance', fontsize=12, fontweight='bold', y=0.98)
    
    save_path = output_dir / 'Figure_Channel_Ratios.png'
    plt.savefig(save_path, dpi=300, bbox_inches='tight', facecolor='white')
    plt.close()
    
    print(f"✓ Saved: {save_path.name}")

# =============================================================================
# FIGURE 6: Detailed Pairwise Correlations
# =============================================================================

def create_pairwise_correlations(metrics_df, output_dir):
    """Create detailed pairwise correlation plots."""
    
    fig = plt.figure(figsize=(12, 10))
    gs = GridSpec(3, 3, figure=fig, hspace=0.4, wspace=0.35)
    
    pairs = [
        ('piezo1', 'piezo2', 'Piezo1 vs Piezo2'),
        ('piezo1', 'trpa1', 'Piezo1 vs TRPA1'),
        ('piezo1', 'trpv4', 'Piezo1 vs TRPV4'),
        ('piezo2', 'trpa1', 'Piezo2 vs TRPA1'),
        ('piezo2', 'trpv4', 'Piezo2 vs TRPV4'),
        ('trpa1', 'trpv4', 'TRPA1 vs TRPV4'),
    ]
    
    panel_labels = ['A', 'B', 'C', 'D', 'E', 'F']
    
    for idx, ((ch1, ch2, title), label) in enumerate(zip(pairs, panel_labels)):
        row = idx // 3
        col = idx % 3
        ax = fig.add_subplot(gs[row, col])
        
        # Separate by condition
        for cond, color, marker in [('Physiology', CONDITION_COLORS['Physiology'], 'o'),
                                     ('Pathology', CONDITION_COLORS['Pathology'], 's')]:
            subset = metrics_df[metrics_df['Condition'] == cond]
            x = subset[f'{ch1}_iPeak']
            y = subset[f'{ch2}_iPeak']
            
            ax.scatter(x, y, c=color, marker=marker, s=80, alpha=0.8, 
                      edgecolors='white', linewidth=1, label=cond)
            
            # Fit line per condition
            valid = ~(np.isnan(x) | np.isnan(y))
            if valid.sum() >= 2:
                try:
                    z = np.polyfit(x[valid], y[valid], 1)
                    x_line = np.linspace(x[valid].min(), x[valid].max(), 50)
                    ax.plot(x_line, np.polyval(z, x_line), '--', color=color, alpha=0.5, linewidth=1)
                except:
                    pass
        
        # Overall correlation
        x_all = metrics_df[f'{ch1}_iPeak']
        y_all = metrics_df[f'{ch2}_iPeak']
        
        valid = ~(np.isnan(x_all) | np.isnan(y_all))
        if valid.sum() >= 3:
            r_all, p_all = stats.pearsonr(x_all[valid], y_all[valid])
            
            # Condition-specific correlations
            physio_subset = metrics_df[metrics_df['Condition'] == 'Physiology'].dropna(subset=[f'{ch1}_iPeak', f'{ch2}_iPeak'])
            patho_subset = metrics_df[metrics_df['Condition'] == 'Pathology'].dropna(subset=[f'{ch1}_iPeak', f'{ch2}_iPeak'])
            
            text = f'All: r={r_all:.2f}'
            try:
                if len(physio_subset) >= 2:
                    r_physio, _ = stats.pearsonr(physio_subset[f'{ch1}_iPeak'], physio_subset[f'{ch2}_iPeak'])
                    text += f'\nP: r={r_physio:.2f}'
            except:
                pass
            try:
                if len(patho_subset) >= 2:
                    r_patho, _ = stats.pearsonr(patho_subset[f'{ch1}_iPeak'], patho_subset[f'{ch2}_iPeak'])
                    text += f'\nT: r={r_patho:.2f}'
            except:
                pass
            
            ax.text(0.05, 0.95, text, transform=ax.transAxes, fontsize=7, va='top',
                   bbox=dict(boxstyle='round', facecolor='white', alpha=0.8))
        
        ax.set_xlabel(f'{ch1.upper()} |iPeak| (mA/cm²)', fontsize=8)
        ax.set_ylabel(f'{ch2.upper()} |iPeak| (mA/cm²)', fontsize=8)
        ax.set_title(title, fontsize=9, fontweight='bold')
        ax.text(-0.15, 1.05, label, transform=ax.transAxes, fontsize=12, fontweight='bold')
        
        if idx == 0:
            ax.legend(loc='lower right', fontsize=7)
    
    # Panel G-I: Summary statistics
    ax_g = fig.add_subplot(gs[2, :])
    ax_g.axis('off')
    
    # Create comprehensive correlation summary table
    channels = ['piezo1', 'piezo2', 'trpa1', 'trpv4']
    channel_names = ['Piezo1', 'Piezo2', 'TRPA1', 'TRPV4']
    
    # Build table
    header = ['Pair', 'r (All)', 'r (Physio)', 'r (Patho)', 'Δr (P→T)', 'Interpretation']
    table_rows = [header]
    
    for ch1, ch2, title in pairs:
        name1 = ch1.upper() if ch1.startswith('trp') else ch1.capitalize()
        name2 = ch2.upper() if ch2.startswith('trp') else ch2.capitalize()
        
        # Handle NaN values
        valid_all = metrics_df.dropna(subset=[f'{ch1}_iPeak', f'{ch2}_iPeak'])
        physio_subset = valid_all[valid_all['Condition'] == 'Physiology']
        patho_subset = valid_all[valid_all['Condition'] == 'Pathology']
        
        try:
            r_all, _ = stats.pearsonr(valid_all[f'{ch1}_iPeak'], valid_all[f'{ch2}_iPeak'])
        except:
            r_all = np.nan
        
        try:
            r_physio, _ = stats.pearsonr(physio_subset[f'{ch1}_iPeak'], physio_subset[f'{ch2}_iPeak']) if len(physio_subset) >= 2 else (np.nan, np.nan)
        except:
            r_physio = np.nan
        
        try:
            r_patho, _ = stats.pearsonr(patho_subset[f'{ch1}_iPeak'], patho_subset[f'{ch2}_iPeak']) if len(patho_subset) >= 2 else (np.nan, np.nan)
        except:
            r_patho = np.nan
        
        if not np.isnan(r_physio) and not np.isnan(r_patho):
            delta_r = r_patho - r_physio
        else:
            delta_r = np.nan
        
        # Interpretation
        if np.isnan(delta_r):
            interp = 'N/A'
        elif delta_r > 0.3:
            interp = '↑ Coupling'
        elif delta_r < -0.3:
            interp = '↓ Decoupling'
        else:
            interp = '→ Stable'
        
        r_all_str = f'{r_all:.2f}' if not np.isnan(r_all) else 'N/A'
        r_physio_str = f'{r_physio:.2f}' if not np.isnan(r_physio) else 'N/A'
        r_patho_str = f'{r_patho:.2f}' if not np.isnan(r_patho) else 'N/A'
        delta_r_str = f'{delta_r:+.2f}' if not np.isnan(delta_r) else 'N/A'
        
        table_rows.append([f'{name1}-{name2}', r_all_str, r_physio_str, 
                          r_patho_str, delta_r_str, interp])
    
    table = ax_g.table(cellText=table_rows, loc='center', cellLoc='center')
    table.auto_set_font_size(False)
    table.set_fontsize(9)
    table.scale(1.1, 1.4)
    
    # Color header
    for i in range(6):
        table[(0, i)].set_facecolor('#e0e0e0')
        table[(0, i)].set_text_props(fontweight='bold')
    
    ax_g.set_title('Cross-Channel Correlation Summary', fontsize=11, fontweight='bold', y=0.95)
    ax_g.text(-0.02, 0.95, 'G', transform=ax_g.transAxes, fontsize=12, fontweight='bold')
    
    plt.suptitle('Pairwise Channel Correlations: Physiology vs Pathology', fontsize=12, fontweight='bold', y=0.98)
    
    save_path = output_dir / 'Figure_Pairwise_Correlations.png'
    plt.savefig(save_path, dpi=300, bbox_inches='tight', facecolor='white')
    plt.close()
    
    print(f"✓ Saved: {save_path.name}")

# =============================================================================
# STATISTICAL ANALYSIS
# =============================================================================

def perform_statistical_analysis(metrics_df, output_dir):
    """Perform comprehensive statistical analysis."""
    
    results = []
    
    channels = ['piezo1', 'piezo2', 'trpa1', 'trpv4']
    channel_names = ['Piezo1', 'Piezo2', 'TRPA1', 'TRPV4']
    
    # 1. T-tests for Physiology vs Pathology
    print("\n" + "="*60)
    print("STATISTICAL ANALYSIS")
    print("="*60)
    
    print("\n1. Physiology vs Pathology (t-test):")
    print("-"*50)
    
    for ch, name in zip(channels, channel_names):
        physio = metrics_df[metrics_df['Condition'] == 'Physiology'][f'{ch}_iPeak']
        patho = metrics_df[metrics_df['Condition'] == 'Pathology'][f'{ch}_iPeak']
        
        t_stat, p_val = stats.ttest_ind(physio, patho)
        
        sig = '*' if p_val < 0.05 else ''
        sig += '*' if p_val < 0.01 else ''
        sig += '*' if p_val < 0.001 else ''
        
        print(f"  {name}: Physio={physio.mean():.2f}±{physio.std():.2f}, "
              f"Patho={patho.mean():.2f}±{patho.std():.2f}, p={p_val:.4f} {sig}")
        
        results.append({
            'Test': 'T-test (Physio vs Patho)',
            'Channel': name,
            'Physio_mean': physio.mean(),
            'Physio_std': physio.std(),
            'Patho_mean': patho.mean(),
            'Patho_std': patho.std(),
            't_statistic': t_stat,
            'p_value': p_val,
            'significant': p_val < 0.05,
        })
    
    # 2. Cross-channel correlations
    print("\n2. Cross-Channel Correlations:")
    print("-"*50)
    
    for i in range(4):
        for j in range(i+1, 4):
            ch1, ch2 = channels[i], channels[j]
            name1, name2 = channel_names[i], channel_names[j]
            
            # Overall
            r_all, p_all = stats.pearsonr(metrics_df[f'{ch1}_iPeak'], metrics_df[f'{ch2}_iPeak'])
            
            # Physiology
            physio = metrics_df[metrics_df['Condition'] == 'Physiology']
            r_physio, p_physio = stats.pearsonr(physio[f'{ch1}_iPeak'], physio[f'{ch2}_iPeak'])
            
            # Pathology
            patho = metrics_df[metrics_df['Condition'] == 'Pathology']
            r_patho, p_patho = stats.pearsonr(patho[f'{ch1}_iPeak'], patho[f'{ch2}_iPeak'])
            
            print(f"  {name1}-{name2}: All r={r_all:.2f}, Physio r={r_physio:.2f}, Patho r={r_patho:.2f}")
            
            results.append({
                'Test': 'Correlation',
                'Pair': f'{name1}-{name2}',
                'r_all': r_all,
                'p_all': p_all,
                'r_physio': r_physio,
                'p_physio': p_physio,
                'r_patho': r_patho,
                'p_patho': p_patho,
                'delta_r': r_patho - r_physio,
            })
    
    # Save results
    results_df = pd.DataFrame(results)
    results_df.to_csv(output_dir / 'Statistical_Analysis.csv', index=False)
    print(f"\n✓ Saved: Statistical_Analysis.csv")
    
    return results_df

# =============================================================================
# MAIN
# =============================================================================

def main():
    print("=" * 70)
    print("ALL MECHANOSENSITIVE CHANNELS: COMPREHENSIVE CORRELATION ANALYSIS")
    print("Piezo1, Piezo2, TRPA1, TRPV4")
    print("=" * 70)
    
    output_dir = Path("all_channels_correlation")
    output_dir.mkdir(exist_ok=True)
    
    # Load data
    print("\n[1] Loading data...")
    data = load_all_data(BASE_PATH)
    
    for channel in ['piezo1', 'piezo2', 'trpa1', 'trpv4']:
        print(f"    {channel.upper()}: {len(data[channel]['physio'])} physio, {len(data[channel]['patho'])} patho")
    
    # Extract metrics
    print("\n[2] Extracting metrics...")
    metrics_df = extract_peak_metrics(data)
    metrics_df.to_csv(output_dir / 'All_Channels_Metrics.csv', index=False)
    print(f"✓ Saved: All_Channels_Metrics.csv")
    print(f"\n{metrics_df.to_string()}")
    
    # Create figures
    print("\n[3] Creating overview figure...")
    create_all_channels_overlay(data, output_dir)
    
    print("\n[4] Creating correlation matrices...")
    corr_all, corr_physio, corr_patho = create_correlation_matrix(metrics_df, output_dir)
    
    print("\n[5] Creating scatter matrix...")
    create_scatter_matrix(metrics_df, output_dir)
    
    print("\n[6] Creating comprehensive heatmap...")
    create_comprehensive_heatmap(metrics_df, output_dir)
    
    print("\n[7] Creating ratio analysis...")
    create_ratio_analysis(metrics_df, output_dir)
    
    print("\n[8] Creating pairwise correlations...")
    create_pairwise_correlations(metrics_df, output_dir)
    
    print("\n[9] Performing statistical analysis...")
    stats_df = perform_statistical_analysis(metrics_df, output_dir)
    
    print("\n" + "=" * 70)
    print(f"Complete! All files saved in: {output_dir}/")
    print("=" * 70)

if __name__ == "__main__":
    main()