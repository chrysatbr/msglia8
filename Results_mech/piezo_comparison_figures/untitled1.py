#!/usr/bin/env python3
"""
Piezo1 vs Piezo2 Comparative Analysis
======================================
Additional publication-quality figures:
1. Direct Piezo1 vs Piezo2 comparison
2. Phase plots (V vs dV/dt)
3. Kinetics analysis (time constants)
4. Current density comparison
5. Mechanosensitivity curves (Po vs Force)
6. Correlation heatmap
7. Area Under Curve analysis
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from pathlib import Path
from scipy import stats
from scipy.optimize import curve_fit
import warnings
warnings.filterwarnings('ignore')

# =============================================================================
# CONFIGURATION
# =============================================================================

BASE_PATH = Path("C:/Users/tsimp/msglia1-main/Results_mech")

# Piezo1 datasets
PIEZO1 = {
    "Tsirka M23": "piezo1/m23_tsirka/2500ms (real time 0.45s)/Piezo1_dynamics.txt",
    "Tsirka M30": "piezo1/m30_tssirka/2500ms (real 0.27s)/Piezo1_dynamics.txt",
    "Tsirka M32": "piezo1/m32_tsirka/2500ms (real 0.3s)/Piezo1_dynamics.txt",
    "Ohgomori 100.1": "piezo1/ohgomori 100.1/2500ms (real time 8.79s)/Piezo1_dynamics.txt",
    "Ohgomori 100.6": "piezo1/ohgomori 100.6/2500ms (real time 4s)/Piezo1_dynamics.txt",
    "Ohgomori 15": "piezo1/ohgomori 15/2500ms (real time 1.98s)/Piezo1_dynamics.txt",
}

# Piezo2 datasets
PIEZO2 = {
    "Tsirka M23": "piezo2/m23_tsirka/2500ms (real time 0.45s)/Piezo2_dynamics.txt",
    "Tsirka M30": "piezo2/m30_tssirka/2500ms (real 0.23s)/Piezo2_dynamics.txt",
    "Tsirka M32": "piezo2/m32_tsirka/2500ms (real 0.3s)/Piezo2_dynamics.txt",
    "Ohgomori 100.1": "piezo2/ohgomori 100.1/2500ms (real time 8.79s)/Piezo2_dynamics.txt",
    "Ohgomori 100.6": "piezo2/ohgomori 100.6/2500ms (real time 4s)/Piezo2_dynamics.txt",
    "Ohgomori 15": "piezo2/ohgomori 15/2500ms (real time 1.98s)/Piezo2_dynamics.txt",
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
    'xtick.labelsize': 9,
    'ytick.labelsize': 9,
    'legend.fontsize': 8,
    'legend.frameon': False,
    'figure.dpi': 300,
})

# Colors
PIEZO1_COLOR = '#1b7837'  # Green
PIEZO2_COLOR = '#762a83'  # Purple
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

def load_all_data(base_path):
    """Load all Piezo1 and Piezo2 data."""
    piezo1_data = {}
    piezo2_data = {}
    
    for name, path in PIEZO1.items():
        df = load_dataset(base_path / path)
        if df is not None:
            piezo1_data[name] = df
            
    for name, path in PIEZO2.items():
        df = load_dataset(base_path / path)
        if df is not None:
            piezo2_data[name] = df
    
    return piezo1_data, piezo2_data

# =============================================================================
# ANALYSIS FUNCTIONS
# =============================================================================

def compute_derivative(t, y):
    """Compute numerical derivative."""
    dt = np.diff(t)
    dy = np.diff(y)
    return t[:-1] + dt/2, dy/dt

def compute_time_to_peak(t, y, find_min=True):
    """Find time to reach peak (min or max)."""
    if find_min:
        idx = np.argmin(y)
    else:
        idx = np.argmax(y)
    return t[idx], y[idx]

def compute_auc(t, y):
    """Compute area under curve using trapezoidal rule."""
    return np.trapz(np.abs(y), t)

def compute_rise_time(t, y, percent=90):
    """Compute rise time (10% to 90% of peak)."""
    y_baseline = y[0]
    if np.min(y) < y_baseline:  # Negative-going
        y_peak = np.min(y)
        y_10 = y_baseline + 0.1 * (y_peak - y_baseline)
        y_90 = y_baseline + 0.9 * (y_peak - y_baseline)
        idx_10 = np.argmax(y < y_10)
        idx_90 = np.argmax(y < y_90)
    else:  # Positive-going
        y_peak = np.max(y)
        y_10 = y_baseline + 0.1 * (y_peak - y_baseline)
        y_90 = y_baseline + 0.9 * (y_peak - y_baseline)
        idx_10 = np.argmax(y > y_10)
        idx_90 = np.argmax(y > y_90)
    
    if idx_90 > idx_10:
        return t[idx_90] - t[idx_10]
    return np.nan

def exponential_decay(t, A, tau, C):
    """Single exponential decay function."""
    return A * np.exp(-t/tau) + C

def fit_decay_tau(t, y, start_idx=None):
    """Fit exponential decay to get time constant."""
    if start_idx is None:
        start_idx = np.argmin(y) if np.min(y) < y[0] else np.argmax(y)
    
    t_fit = t[start_idx:] - t[start_idx]
    y_fit = y[start_idx:]
    
    try:
        popt, _ = curve_fit(exponential_decay, t_fit, y_fit, 
                           p0=[y_fit[0]-y_fit[-1], 100, y_fit[-1]],
                           maxfev=5000)
        return popt[1]  # tau
    except:
        return np.nan

# =============================================================================
# FIGURE 1: Piezo1 vs Piezo2 Direct Comparison
# =============================================================================

def create_piezo_comparison_figure(piezo1_data, piezo2_data, output_dir):
    """Direct comparison of Piezo1 vs Piezo2 in same cells."""
    
    # Find common cells
    common_cells = set(piezo1_data.keys()) & set(piezo2_data.keys())
    
    fig = plt.figure(figsize=(7.2, 8))
    gs = GridSpec(3, 2, figure=fig, hspace=0.35, wspace=0.35)
    
    # Panel A: iPiezo currents overlay
    ax_a = fig.add_subplot(gs[0, 0])
    for cell in common_cells:
        df1 = piezo1_data[cell]
        df2 = piezo2_data[cell]
        ax_a.plot(df1['t'], df1['ipiezo'], color=PIEZO1_COLOR, alpha=0.6, linewidth=1)
        ax_a.plot(df2['t'], df2['ipiezo'], color=PIEZO2_COLOR, alpha=0.6, linewidth=1)
    
    ax_a.plot([], [], color=PIEZO1_COLOR, label='Piezo1', linewidth=2)
    ax_a.plot([], [], color=PIEZO2_COLOR, label='Piezo2', linewidth=2)
    ax_a.set_xlabel('Time (ms)')
    ax_a.set_ylabel('$I_{Piezo}$ (mA/cm²)')
    ax_a.set_title('Piezo Channel Currents')
    ax_a.legend(loc='best')
    ax_a.text(-0.15, 1.05, 'A', transform=ax_a.transAxes, fontsize=12, fontweight='bold')
    
    # Panel B: Voltage responses
    ax_b = fig.add_subplot(gs[0, 1])
    for cell in common_cells:
        df1 = piezo1_data[cell]
        df2 = piezo2_data[cell]
        ax_b.plot(df1['t'], df1['v'], color=PIEZO1_COLOR, alpha=0.6, linewidth=1)
        ax_b.plot(df2['t'], df2['v'], color=PIEZO2_COLOR, alpha=0.6, linewidth=1)
    
    ax_b.set_xlabel('Time (ms)')
    ax_b.set_ylabel('Membrane Voltage (mV)')
    ax_b.set_title('Voltage Response')
    ax_b.text(-0.15, 1.05, 'B', transform=ax_b.transAxes, fontsize=12, fontweight='bold')
    
    # Panel C: Po comparison
    ax_c = fig.add_subplot(gs[1, 0])
    for cell in common_cells:
        df1 = piezo1_data[cell]
        df2 = piezo2_data[cell]
        ax_c.plot(df1['t'], df1['Po'], color=PIEZO1_COLOR, alpha=0.6, linewidth=1)
        ax_c.plot(df2['t'], df2['Po'], color=PIEZO2_COLOR, alpha=0.6, linewidth=1)
    
    ax_c.set_xlabel('Time (ms)')
    ax_c.set_ylabel('Open Probability ($P_o$)')
    ax_c.set_title('Channel Gating')
    ax_c.text(-0.15, 1.05, 'C', transform=ax_c.transAxes, fontsize=12, fontweight='bold')
    
    # Panel D: Bar comparison of peak currents
    ax_d = fig.add_subplot(gs[1, 1])
    
    piezo1_peaks = [piezo1_data[c]['ipiezo'].min() for c in common_cells]
    piezo2_peaks = [piezo2_data[c]['ipiezo'].min() for c in common_cells]
    
    x = np.arange(len(common_cells))
    width = 0.35
    
    bars1 = ax_d.bar(x - width/2, np.abs(piezo1_peaks), width, label='Piezo1', 
                     color=PIEZO1_COLOR, alpha=0.8, edgecolor='black', linewidth=0.5)
    bars2 = ax_d.bar(x + width/2, np.abs(piezo2_peaks), width, label='Piezo2', 
                     color=PIEZO2_COLOR, alpha=0.8, edgecolor='black', linewidth=0.5)
    
    ax_d.set_ylabel('|Peak Current| (mA/cm²)')
    ax_d.set_title('Peak Current Comparison')
    ax_d.set_xticks(x)
    ax_d.set_xticklabels([c.split()[-1] for c in common_cells], rotation=45, ha='right')
    ax_d.legend()
    ax_d.text(-0.15, 1.05, 'D', transform=ax_d.transAxes, fontsize=12, fontweight='bold')
    
    # Panel E: Scatter - Piezo1 vs Piezo2 peak currents
    ax_e = fig.add_subplot(gs[2, 0])
    ax_e.scatter(np.abs(piezo1_peaks), np.abs(piezo2_peaks), 
                s=80, c='black', alpha=0.7, edgecolors='white', linewidth=1)
    
    # Add regression line
    r, p = stats.pearsonr(np.abs(piezo1_peaks), np.abs(piezo2_peaks))
    z = np.polyfit(np.abs(piezo1_peaks), np.abs(piezo2_peaks), 1)
    x_line = np.linspace(min(np.abs(piezo1_peaks)), max(np.abs(piezo1_peaks)), 100)
    ax_e.plot(x_line, np.polyval(z, x_line), '--', color='gray', alpha=0.7)
    ax_e.text(0.05, 0.95, f'r = {r:.3f}\np = {p:.3f}', transform=ax_e.transAxes, 
             fontsize=9, va='top')
    
    ax_e.set_xlabel('|Piezo1 Peak| (mA/cm²)')
    ax_e.set_ylabel('|Piezo2 Peak| (mA/cm²)')
    ax_e.set_title('Piezo1 vs Piezo2 Correlation')
    ax_e.text(-0.15, 1.05, 'E', transform=ax_e.transAxes, fontsize=12, fontweight='bold')
    
    # Panel F: Ratio Piezo1/Piezo2
    ax_f = fig.add_subplot(gs[2, 1])
    ratios = np.array(np.abs(piezo1_peaks)) / np.array(np.abs(piezo2_peaks))
    
    bars = ax_f.bar(x, ratios, color='gray', alpha=0.8, edgecolor='black', linewidth=0.5)
    ax_f.axhline(y=1, color='red', linestyle='--', linewidth=1, label='Equal')
    ax_f.set_ylabel('Piezo1/Piezo2 Ratio')
    ax_f.set_title('Current Ratio')
    ax_f.set_xticks(x)
    ax_f.set_xticklabels([c.split()[-1] for c in common_cells], rotation=45, ha='right')
    ax_f.text(-0.15, 1.05, 'F', transform=ax_f.transAxes, fontsize=12, fontweight='bold')
    
    plt.suptitle('Piezo1 vs Piezo2: Direct Comparison', fontsize=12, fontweight='bold', y=0.98)
    
    save_path = output_dir / 'Figure_Piezo1_vs_Piezo2_Comparison.png'
    plt.savefig(save_path, dpi=300, bbox_inches='tight', facecolor='white')
    plt.savefig(output_dir / 'Figure_Piezo1_vs_Piezo2_Comparison.pdf', bbox_inches='tight')
    plt.close()
    
    print(f"✓ Saved: {save_path.name}")
    return save_path

# =============================================================================
# FIGURE 2: Phase Plots
# =============================================================================

def create_phase_plots(piezo1_data, piezo2_data, output_dir):
    """Phase plots showing V vs dV/dt dynamics."""
    
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.5))
    
    # Piezo1 phase plot
    for name, df in piezo1_data.items():
        t, dvdt = compute_derivative(df['t'].values, df['v'].values)
        v = df['v'].values[:-1]
        color = PATHO_COLOR if 'Tsirka' in name else PHYSIO_COLOR
        axes[0].plot(v, dvdt, alpha=0.6, linewidth=1, color=color)
    
    axes[0].axhline(y=0, color='gray', linestyle='--', alpha=0.5)
    axes[0].set_xlabel('Membrane Voltage (mV)')
    axes[0].set_ylabel('dV/dt (mV/ms)')
    axes[0].set_title('Piezo1: Phase Plot')
    
    # Piezo2 phase plot
    for name, df in piezo2_data.items():
        t, dvdt = compute_derivative(df['t'].values, df['v'].values)
        v = df['v'].values[:-1]
        color = PATHO_COLOR if 'Tsirka' in name else PHYSIO_COLOR
        axes[1].plot(v, dvdt, alpha=0.6, linewidth=1, color=color)
    
    axes[1].axhline(y=0, color='gray', linestyle='--', alpha=0.5)
    axes[1].set_xlabel('Membrane Voltage (mV)')
    axes[1].set_ylabel('dV/dt (mV/ms)')
    axes[1].set_title('Piezo2: Phase Plot')
    
    # Legend
    from matplotlib.patches import Patch
    legend_elements = [Patch(facecolor=PHYSIO_COLOR, label='Physiology'),
                       Patch(facecolor=PATHO_COLOR, label='Pathology')]
    fig.legend(handles=legend_elements, loc='upper center', ncol=2, 
               bbox_to_anchor=(0.5, 1.02), frameon=False)
    
    plt.tight_layout()
    save_path = output_dir / 'Figure_Phase_Plots.png'
    plt.savefig(save_path, dpi=300, bbox_inches='tight', facecolor='white')
    plt.savefig(output_dir / 'Figure_Phase_Plots.pdf', bbox_inches='tight')
    plt.close()
    
    print(f"✓ Saved: {save_path.name}")

# =============================================================================
# FIGURE 3: Kinetics Analysis
# =============================================================================

def create_kinetics_figure(piezo1_data, piezo2_data, output_dir):
    """Analyze and compare channel kinetics."""
    
    fig = plt.figure(figsize=(10, 8))
    gs = GridSpec(2, 3, figure=fig, hspace=0.35, wspace=0.35)
    
    # Compute metrics for all cells
    metrics = []
    for name, df in piezo1_data.items():
        t_peak, i_peak = compute_time_to_peak(df['t'].values, df['ipiezo'].values)
        rise = compute_rise_time(df['t'].values, df['ipiezo'].values)
        auc = compute_auc(df['t'].values, df['ipiezo'].values)
        tau = fit_decay_tau(df['t'].values, df['ipiezo'].values)
        
        metrics.append({
            'Cell': name,
            'Channel': 'Piezo1',
            'Condition': 'Pathology' if 'Tsirka' in name else 'Physiology',
            'Time_to_Peak': t_peak,
            'Peak_Current': i_peak,
            'Rise_Time': rise,
            'AUC': auc,
            'Tau_decay': tau
        })
    
    for name, df in piezo2_data.items():
        t_peak, i_peak = compute_time_to_peak(df['t'].values, df['ipiezo'].values)
        rise = compute_rise_time(df['t'].values, df['ipiezo'].values)
        auc = compute_auc(df['t'].values, df['ipiezo'].values)
        tau = fit_decay_tau(df['t'].values, df['ipiezo'].values)
        
        metrics.append({
            'Cell': name,
            'Channel': 'Piezo2',
            'Condition': 'Pathology' if 'Tsirka' in name else 'Physiology',
            'Time_to_Peak': t_peak,
            'Peak_Current': i_peak,
            'Rise_Time': rise,
            'AUC': auc,
            'Tau_decay': tau
        })
    
    metrics_df = pd.DataFrame(metrics)
    
    # Panel A: Time to Peak comparison
    ax_a = fig.add_subplot(gs[0, 0])
    p1 = metrics_df[metrics_df['Channel'] == 'Piezo1']['Time_to_Peak']
    p2 = metrics_df[metrics_df['Channel'] == 'Piezo2']['Time_to_Peak']
    
    bp = ax_a.boxplot([p1.dropna(), p2.dropna()], labels=['Piezo1', 'Piezo2'], 
                      patch_artist=True)
    bp['boxes'][0].set_facecolor(PIEZO1_COLOR)
    bp['boxes'][1].set_facecolor(PIEZO2_COLOR)
    ax_a.set_ylabel('Time to Peak (ms)')
    ax_a.set_title('Activation Speed')
    ax_a.text(-0.15, 1.05, 'A', transform=ax_a.transAxes, fontsize=12, fontweight='bold')
    
    # Panel B: Peak Current comparison
    ax_b = fig.add_subplot(gs[0, 1])
    p1 = np.abs(metrics_df[metrics_df['Channel'] == 'Piezo1']['Peak_Current'])
    p2 = np.abs(metrics_df[metrics_df['Channel'] == 'Piezo2']['Peak_Current'])
    
    bp = ax_b.boxplot([p1.dropna(), p2.dropna()], labels=['Piezo1', 'Piezo2'],
                      patch_artist=True)
    bp['boxes'][0].set_facecolor(PIEZO1_COLOR)
    bp['boxes'][1].set_facecolor(PIEZO2_COLOR)
    ax_b.set_ylabel('|Peak Current| (mA/cm²)')
    ax_b.set_title('Current Amplitude')
    ax_b.text(-0.15, 1.05, 'B', transform=ax_b.transAxes, fontsize=12, fontweight='bold')
    
    # Panel C: AUC comparison
    ax_c = fig.add_subplot(gs[0, 2])
    p1 = metrics_df[metrics_df['Channel'] == 'Piezo1']['AUC']
    p2 = metrics_df[metrics_df['Channel'] == 'Piezo2']['AUC']
    
    bp = ax_c.boxplot([p1.dropna(), p2.dropna()], labels=['Piezo1', 'Piezo2'],
                      patch_artist=True)
    bp['boxes'][0].set_facecolor(PIEZO1_COLOR)
    bp['boxes'][1].set_facecolor(PIEZO2_COLOR)
    ax_c.set_ylabel('AUC (charge transfer)')
    ax_c.set_title('Total Current')
    ax_c.text(-0.15, 1.05, 'C', transform=ax_c.transAxes, fontsize=12, fontweight='bold')
    
    # Panel D: By condition - Piezo1
    ax_d = fig.add_subplot(gs[1, 0])
    p1_phys = np.abs(metrics_df[(metrics_df['Channel'] == 'Piezo1') & 
                                 (metrics_df['Condition'] == 'Physiology')]['Peak_Current'])
    p1_path = np.abs(metrics_df[(metrics_df['Channel'] == 'Piezo1') & 
                                 (metrics_df['Condition'] == 'Pathology')]['Peak_Current'])
    
    x = [0, 1]
    ax_d.bar(x, [p1_phys.mean(), p1_path.mean()], 
            yerr=[p1_phys.std(), p1_path.std()],
            color=[PHYSIO_COLOR, PATHO_COLOR], capsize=4, alpha=0.8,
            edgecolor='black', linewidth=0.5)
    ax_d.scatter(np.zeros(len(p1_phys)), p1_phys, color='black', s=30, alpha=0.6, zorder=5)
    ax_d.scatter(np.ones(len(p1_path)), p1_path, color='black', s=30, alpha=0.6, zorder=5)
    ax_d.set_xticks(x)
    ax_d.set_xticklabels(['Physiology', 'Pathology'])
    ax_d.set_ylabel('|Peak Piezo1| (mA/cm²)')
    ax_d.set_title('Piezo1 by Condition')
    ax_d.text(-0.15, 1.05, 'D', transform=ax_d.transAxes, fontsize=12, fontweight='bold')
    
    # Panel E: By condition - Piezo2
    ax_e = fig.add_subplot(gs[1, 1])
    p2_phys = np.abs(metrics_df[(metrics_df['Channel'] == 'Piezo2') & 
                                 (metrics_df['Condition'] == 'Physiology')]['Peak_Current'])
    p2_path = np.abs(metrics_df[(metrics_df['Channel'] == 'Piezo2') & 
                                 (metrics_df['Condition'] == 'Pathology')]['Peak_Current'])
    
    ax_e.bar(x, [p2_phys.mean() if len(p2_phys)>0 else 0, p2_path.mean()], 
            yerr=[p2_phys.std() if len(p2_phys)>0 else 0, p2_path.std()],
            color=[PHYSIO_COLOR, PATHO_COLOR], capsize=4, alpha=0.8,
            edgecolor='black', linewidth=0.5)
    if len(p2_phys) > 0:
        ax_e.scatter(np.zeros(len(p2_phys)), p2_phys, color='black', s=30, alpha=0.6, zorder=5)
    ax_e.scatter(np.ones(len(p2_path)), p2_path, color='black', s=30, alpha=0.6, zorder=5)
    ax_e.set_xticks(x)
    ax_e.set_xticklabels(['Physiology', 'Pathology'])
    ax_e.set_ylabel('|Peak Piezo2| (mA/cm²)')
    ax_e.set_title('Piezo2 by Condition')
    ax_e.text(-0.15, 1.05, 'E', transform=ax_e.transAxes, fontsize=12, fontweight='bold')
    
    # Panel F: Po max comparison
    ax_f = fig.add_subplot(gs[1, 2])
    p1_po = metrics_df[metrics_df['Channel'] == 'Piezo1']
    p2_po = metrics_df[metrics_df['Channel'] == 'Piezo2']
    
    # Get Po_max from original data
    p1_po_vals = [piezo1_data[c]['Po'].max() for c in piezo1_data.keys()]
    p2_po_vals = [piezo2_data[c]['Po'].max() for c in piezo2_data.keys()]
    
    bp = ax_f.boxplot([p1_po_vals, p2_po_vals], labels=['Piezo1', 'Piezo2'],
                      patch_artist=True)
    bp['boxes'][0].set_facecolor(PIEZO1_COLOR)
    bp['boxes'][1].set_facecolor(PIEZO2_COLOR)
    ax_f.set_ylabel('Maximum $P_o$')
    ax_f.set_title('Peak Open Probability')
    ax_f.text(-0.15, 1.05, 'F', transform=ax_f.transAxes, fontsize=12, fontweight='bold')
    
    plt.suptitle('Piezo Channel Kinetics Analysis', fontsize=12, fontweight='bold', y=0.98)
    
    save_path = output_dir / 'Figure_Kinetics_Analysis.png'
    plt.savefig(save_path, dpi=300, bbox_inches='tight', facecolor='white')
    plt.savefig(output_dir / 'Figure_Kinetics_Analysis.pdf', bbox_inches='tight')
    plt.close()
    
    # Save metrics
    metrics_df.to_csv(output_dir / 'Piezo_kinetics_metrics.csv', index=False)
    
    print(f"✓ Saved: {save_path.name}")
    return metrics_df

# =============================================================================
# FIGURE 4: Mechanosensitivity Curve
# =============================================================================

def create_mechanosensitivity_figure(piezo1_data, piezo2_data, output_dir):
    """Plot Po vs Force relationship."""
    
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.5))
    
    # Piezo1
    for name, df in piezo1_data.items():
        color = PATHO_COLOR if 'Tsirka' in name else PHYSIO_COLOR
        # Use only points where force is changing (first 500ms typically)
        mask = df['t'] < 500
        axes[0].scatter(df.loc[mask, 'mforce'], df.loc[mask, 'Po'], 
                       alpha=0.3, s=5, c=color)
    
    axes[0].set_xlabel('Mechanical Force')
    axes[0].set_ylabel('Open Probability ($P_o$)')
    axes[0].set_title('Piezo1 Mechanosensitivity')
    
    # Piezo2
    for name, df in piezo2_data.items():
        color = PATHO_COLOR if 'Tsirka' in name else PHYSIO_COLOR
        mask = df['t'] < 500
        axes[1].scatter(df.loc[mask, 'mforce'], df.loc[mask, 'Po'], 
                       alpha=0.3, s=5, c=color)
    
    axes[1].set_xlabel('Mechanical Force')
    axes[1].set_ylabel('Open Probability ($P_o$)')
    axes[1].set_title('Piezo2 Mechanosensitivity')
    
    # Legend
    from matplotlib.patches import Patch
    legend_elements = [Patch(facecolor=PHYSIO_COLOR, label='Physiology'),
                       Patch(facecolor=PATHO_COLOR, label='Pathology')]
    fig.legend(handles=legend_elements, loc='upper center', ncol=2, 
               bbox_to_anchor=(0.5, 1.02), frameon=False)
    
    plt.tight_layout()
    save_path = output_dir / 'Figure_Mechanosensitivity.png'
    plt.savefig(save_path, dpi=300, bbox_inches='tight', facecolor='white')
    plt.savefig(output_dir / 'Figure_Mechanosensitivity.pdf', bbox_inches='tight')
    plt.close()
    
    print(f"✓ Saved: {save_path.name}")

# =============================================================================
# FIGURE 5: Correlation Heatmap
# =============================================================================

def create_correlation_heatmap(piezo1_data, piezo2_data, output_dir):
    """Create correlation heatmap of all variables."""
    
    fig, axes = plt.subplots(1, 2, figsize=(12, 5))
    
    # Combine all Piezo1 data
    all_p1 = []
    for name, df in piezo1_data.items():
        summary = {
            'V_rest': df['v'].iloc[0],
            'V_final': df['v'].iloc[-1],
            'iPiezo_peak': df['ipiezo'].min(),
            'iCa_max': df['ica'].max(),
            'iNa_max': df['ina'].max(),
            'iK_min': df['ik'].min(),
            'Po_max': df['Po'].max(),
        }
        all_p1.append(summary)
    
    df_p1 = pd.DataFrame(all_p1)
    corr_p1 = df_p1.corr()
    
    im1 = axes[0].imshow(corr_p1, cmap='RdBu_r', vmin=-1, vmax=1, aspect='auto')
    axes[0].set_xticks(range(len(corr_p1.columns)))
    axes[0].set_yticks(range(len(corr_p1.columns)))
    axes[0].set_xticklabels(corr_p1.columns, rotation=45, ha='right', fontsize=8)
    axes[0].set_yticklabels(corr_p1.columns, fontsize=8)
    axes[0].set_title('Piezo1 Correlations')
    
    # Add correlation values
    for i in range(len(corr_p1)):
        for j in range(len(corr_p1)):
            text = axes[0].text(j, i, f'{corr_p1.iloc[i, j]:.2f}',
                               ha='center', va='center', fontsize=7,
                               color='white' if abs(corr_p1.iloc[i, j]) > 0.5 else 'black')
    
    # Piezo2
    all_p2 = []
    for name, df in piezo2_data.items():
        summary = {
            'V_rest': df['v'].iloc[0],
            'V_final': df['v'].iloc[-1],
            'iPiezo_peak': df['ipiezo'].min(),
            'iCa_max': df['ica'].max() if not df['ica'].isna().all() else np.nan,
            'iNa_max': df['ina'].max() if not df['ina'].isna().all() else np.nan,
            'iK_min': df['ik'].min() if not df['ik'].isna().all() else np.nan,
            'Po_max': df['Po'].max() if not df['Po'].isna().all() else np.nan,
        }
        all_p2.append(summary)
    
    df_p2 = pd.DataFrame(all_p2).dropna(axis=1, how='all')
    corr_p2 = df_p2.corr()
    
    im2 = axes[1].imshow(corr_p2, cmap='RdBu_r', vmin=-1, vmax=1, aspect='auto')
    axes[1].set_xticks(range(len(corr_p2.columns)))
    axes[1].set_yticks(range(len(corr_p2.columns)))
    axes[1].set_xticklabels(corr_p2.columns, rotation=45, ha='right', fontsize=8)
    axes[1].set_yticklabels(corr_p2.columns, fontsize=8)
    axes[1].set_title('Piezo2 Correlations')
    
    for i in range(len(corr_p2)):
        for j in range(len(corr_p2)):
            text = axes[1].text(j, i, f'{corr_p2.iloc[i, j]:.2f}',
                               ha='center', va='center', fontsize=7,
                               color='white' if abs(corr_p2.iloc[i, j]) > 0.5 else 'black')
    
    fig.colorbar(im2, ax=axes, shrink=0.8, label='Correlation')
    
    plt.tight_layout()
    save_path = output_dir / 'Figure_Correlation_Heatmap.png'
    plt.savefig(save_path, dpi=300, bbox_inches='tight', facecolor='white')
    plt.savefig(output_dir / 'Figure_Correlation_Heatmap.pdf', bbox_inches='tight')
    plt.close()
    
    print(f"✓ Saved: {save_path.name}")

# =============================================================================
# FIGURE 6: Summary Statistics Table
# =============================================================================

def create_summary_table_figure(piezo1_data, piezo2_data, output_dir):
    """Create visual summary table."""
    
    # Compute summary stats
    p1_stats = []
    for name, df in piezo1_data.items():
        p1_stats.append({
            'Cell': name.split()[-1],
            'iPiezo (mA/cm²)': f"{df['ipiezo'].min():.3f}",
            'iCa max': f"{df['ica'].max():.3f}",
            'iNa max': f"{df['ina'].max():.2f}",
            'iK min': f"{df['ik'].min():.2f}",
            'Po max': f"{df['Po'].max():.3f}",
            'ΔV (mV)': f"{df['v'].iloc[-1] - df['v'].iloc[0]:.1f}",
        })
    
    p2_stats = []
    for name, df in piezo2_data.items():
        p2_stats.append({
            'Cell': name.split()[-1],
            'iPiezo (mA/cm²)': f"{df['ipiezo'].min():.3f}",
            'iCa max': f"{df['ica'].max():.5f}" if not df['ica'].isna().all() else 'N/A',
            'iNa max': f"{df['ina'].max():.4f}" if not df['ina'].isna().all() else 'N/A',
            'iK min': f"{df['ik'].min():.3f}" if not df['ik'].isna().all() else 'N/A',
            'Po max': f"{df['Po'].max():.3f}" if not df['Po'].isna().all() else 'N/A',
            'ΔV (mV)': f"{df['v'].iloc[-1] - df['v'].iloc[0]:.1f}",
        })
    
    df1 = pd.DataFrame(p1_stats)
    df2 = pd.DataFrame(p2_stats)
    
    # Save as CSV
    df1.to_csv(output_dir / 'Piezo1_summary_table.csv', index=False)
    df2.to_csv(output_dir / 'Piezo2_summary_table.csv', index=False)
    
    print("✓ Saved summary tables")
    return df1, df2

# =============================================================================
# MAIN
# =============================================================================

def main():
    print("=" * 60)
    print("Piezo1 vs Piezo2: Comprehensive Comparison")
    print("=" * 60)
    
    output_dir = Path("piezo_comparison_figures")
    output_dir.mkdir(exist_ok=True)
    
    # Load data
    print("\n[1] Loading data...")
    piezo1_data, piezo2_data = load_all_data(BASE_PATH)
    print(f"    Piezo1: {len(piezo1_data)} cells")
    print(f"    Piezo2: {len(piezo2_data)} cells")
    
    # Generate figures
    print("\n[2] Generating comparison figures...")
    create_piezo_comparison_figure(piezo1_data, piezo2_data, output_dir)
    
    print("\n[3] Generating phase plots...")
    create_phase_plots(piezo1_data, piezo2_data, output_dir)
    
    print("\n[4] Generating kinetics analysis...")
    metrics_df = create_kinetics_figure(piezo1_data, piezo2_data, output_dir)
    
    print("\n[5] Generating mechanosensitivity curves...")
    create_mechanosensitivity_figure(piezo1_data, piezo2_data, output_dir)
    
    print("\n[6] Generating correlation heatmaps...")
    create_correlation_heatmap(piezo1_data, piezo2_data, output_dir)
    
    print("\n[7] Creating summary tables...")
    create_summary_table_figure(piezo1_data, piezo2_data, output_dir)
    
    print("\n" + "=" * 60)
    print(f"Complete! Files saved in: {output_dir}/")
    print("=" * 60)

if __name__ == "__main__":
    main()