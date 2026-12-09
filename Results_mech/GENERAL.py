#!/usr/bin/env python3
"""
Publication Figure: Mechanosensitive Channels in Microglia
==========================================================
FINAL VERSION - Premium Nature-style

Hero panels (main figure):
b - Stimulus timeline (graphic style)
c - Cumulative TRP fraction (single curve per condition)
d - Integrated response (unified, points-focused)

Supporting (supplementary):
e - Kinetics fingerprint

Design: REMOVE, don't add. One message per panel.
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path
from scipy.ndimage import gaussian_filter1d
from scipy.integrate import cumulative_trapezoid
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
import warnings
warnings.filterwarnings('ignore')

# =============================================================================
# CONFIGURATION
# =============================================================================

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

# Colors - muted, professional
PHYSIO_COLOR = '#4575b4'
PATHO_COLOR = '#d73027'
MECH_COLOR = '#2ca02c'

# Channel markers
CHANNEL_MARKERS = {'piezo1': 'o', 'piezo2': 's', 'trpa1': '^', 'trpv4': 'D'}
CHANNEL_LABELS = {'piezo1': 'Piezo1', 'piezo2': 'Piezo2', 'trpa1': 'TRPA1', 'trpv4': 'TRPV4'}

# Nature-style settings
plt.rcParams.update({
    'font.family': 'sans-serif',
    'font.size': 7,
    'axes.labelsize': 8,
    'axes.titlesize': 8,
    'axes.linewidth': 0.5,
    'axes.spines.top': False,
    'axes.spines.right': False,
    'xtick.labelsize': 7,
    'ytick.labelsize': 7,
    'xtick.major.width': 0.5,
    'ytick.major.width': 0.5,
    'xtick.major.size': 2.5,
    'ytick.major.size': 2.5,
    'lines.linewidth': 1.0,
    'figure.dpi': 300,
    'savefig.dpi': 300,
})

# =============================================================================
# DATA LOADING
# =============================================================================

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

# =============================================================================
# PANEL B: Stimulus Timeline (GRAPHIC)
# =============================================================================

def create_panel_B(ax, data):
    """
    Panel B: Graphic stimulus - mechanical as prominent shaded window,
    chemical stimuli as curves. Minimal legend outside.
    """
    t = data['piezo1']['physio']['Ohgomori 100.1']['t'].values
    mforce = data['piezo1']['physio']['Ohgomori 100.1']['mforce'].values
    oxstress = data['trpa1']['physio']['Ohgomori 100.1']['OxStress'].values
    tnfa = data['trpv4']['physio']['Ohgomori 100.1']['TNFa'].values
    
    # Mechanical: PROMINENT shaded rectangle
    mforce_norm = mforce / (mforce.max() + 1e-10)
    active = mforce_norm > 0.05
    if active.any():
        onset = t[np.where(active)[0][0]]
        offset = t[np.where(active)[0][-1]]
        
        # Full-height shaded window
        rect = Rectangle((onset, 0), offset - onset, 1.12, 
                         facecolor=MECH_COLOR, alpha=0.20, edgecolor='none', zorder=0)
        ax.add_patch(rect)
        
        # Label INSIDE the rectangle, prominent
        ax.text((onset + offset)/2, 0.55, 'Mechanical\npulse', 
               ha='center', va='center', fontsize=7, color=MECH_COLOR, 
               fontweight='bold', alpha=0.9)
    
    # Chemical stimuli normalized to peak
    oxstress_norm = oxstress / (oxstress.max() + 1e-10)
    tnfa_norm = tnfa / (tnfa.max() + 1e-10)
    
    ax.plot(t, oxstress_norm, color='#7570b3', linewidth=1.0, zorder=2)
    ax.plot(t, tnfa_norm, color='#d95f02', linewidth=1.0, zorder=2)
    
    ax.set_xlabel('Time (ms)')
    ax.set_ylabel('Normalized to peak')
    ax.set_xlim(0, 2500)
    ax.set_ylim(0, 1.15)
    
    # Minimal text legend (no box)
    ax.text(2400, 0.12, 'OxStress', color='#7570b3', fontsize=6, ha='right', fontweight='bold')
    ax.text(2400, 0.03, 'TNF-α', color='#d95f02', fontsize=6, ha='right', fontweight='bold')
    
    # Small panel label
    ax.text(-0.08, 1.02, 'b', transform=ax.transAxes, fontsize=9, fontweight='bold')

# =============================================================================
# PANEL C: Cumulative TRP Fraction (SINGLE CURVE PER CONDITION)
# =============================================================================

def create_panel_C(ax, data):
    """
    Panel C: Q_TRP / (Q_TRP + Q_Piezo) over time.
    ONE curve per condition. Clear story in 2 seconds.
    """
    def compute_cumulative_fraction(data, condition):
        cells = list(data['piezo1'][condition].keys())
        fractions = []
        t = None
        
        for cell in cells:
            if cell not in data['piezo1'][condition]:
                continue
            if t is None:
                t = data['piezo1'][condition][cell]['t'].values
            
            i_p1 = np.abs(data['piezo1'][condition][cell]['ipiezo'].values)
            i_p2 = np.abs(data['piezo2'][condition].get(cell, pd.DataFrame({'ipiezo': np.zeros(len(t))}))['ipiezo'].values) if cell in data['piezo2'][condition] else np.zeros(len(t))
            i_a1 = np.abs(data['trpa1'][condition].get(cell, pd.DataFrame({'itrpa1': np.zeros(len(t))}))['itrpa1'].values) if cell in data['trpa1'][condition] else np.zeros(len(t))
            i_v4 = np.abs(data['trpv4'][condition].get(cell, pd.DataFrame({'itrpv4': np.zeros(len(t))}))['itrpv4'].values) if cell in data['trpv4'][condition] else np.zeros(len(t))
            
            i_piezo = i_p1 + i_p2
            i_trp = i_a1 + i_v4
            
            Q_piezo = np.concatenate([[0], cumulative_trapezoid(i_piezo, t)])
            Q_trp = np.concatenate([[0], cumulative_trapezoid(i_trp, t)])
            
            frac = Q_trp / (Q_trp + Q_piezo + 1e-10)
            fractions.append(frac)
        
        return np.array(fractions), t
    
    frac_p, t = compute_cumulative_fraction(data, 'physio')
    frac_t, _ = compute_cumulative_fraction(data, 'patho')
    
    # Mean and subtle SEM
    frac_p_mean = np.mean(frac_p, axis=0)
    frac_p_sem = np.std(frac_p, axis=0) / np.sqrt(len(frac_p))
    frac_t_mean = np.mean(frac_t, axis=0)
    frac_t_sem = np.std(frac_t, axis=0) / np.sqrt(len(frac_t))
    
    # Two clean curves
    ax.plot(t, frac_p_mean, color=PHYSIO_COLOR, linewidth=1.2)
    ax.fill_between(t, frac_p_mean - frac_p_sem, frac_p_mean + frac_p_sem, 
                    color=PHYSIO_COLOR, alpha=0.08, linewidth=0)
    
    ax.plot(t, frac_t_mean, color=PATHO_COLOR, linewidth=1.2)
    ax.fill_between(t, frac_t_mean - frac_t_sem, frac_t_mean + frac_t_sem, 
                    color=PATHO_COLOR, alpha=0.08, linewidth=0)
    
    # Reference at 0.5
    ax.axhline(y=0.5, color='gray', linestyle=':', linewidth=0.4, alpha=0.4)
    
    ax.set_xlabel('Time (ms)')
    ax.set_ylabel('TRP fraction of total charge')
    ax.set_xlim(0, 2500)
    ax.set_ylim(0, 1)
    ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
    
    # End values as small labels
    ax.text(2520, frac_p_mean[-1], f'{frac_p_mean[-1]:.2f}', color=PHYSIO_COLOR, 
            fontsize=6, va='center', fontweight='bold')
    ax.text(2520, frac_t_mean[-1] - 0.04, f'{frac_t_mean[-1]:.2f}', color=PATHO_COLOR, 
            fontsize=6, va='center', fontweight='bold')
    
    # Text legend (no box)
    ax.text(1800, 0.25, 'Physiology', color=PHYSIO_COLOR, fontsize=6, fontweight='bold')
    ax.text(1800, 0.17, 'Pathology', color=PATHO_COLOR, fontsize=6, fontweight='bold')
    
    ax.text(-0.08, 1.02, 'c', transform=ax.transAxes, fontsize=9, fontweight='bold')

# =============================================================================
# PANEL D: Integrated Response (UNIFIED, POINTS-FOCUSED)
# =============================================================================

def create_panel_D(ax, data):
    """
    Panel D: AUC as unified panel with 4 channels.
    Flat bars, emphasis on individual points.
    """
    channels = ['piezo1', 'piezo2', 'trpa1', 'trpv4']
    
    # Compute AUC
    auc_data = {}
    for ch in channels:
        current_col = DATASETS[ch]['current_col']
        auc_data[ch] = {'physio': [], 'patho': []}
        
        for cond in ['physio', 'patho']:
            for cell, df in data[ch][cond].items():
                auc = np.trapz(np.abs(df[current_col].values), df['t'].values)
                auc_data[ch][cond].append(auc)
    
    x = np.arange(len(channels))
    width = 0.38
    np.random.seed(42)
    
    for i, ch in enumerate(channels):
        physio_vals = auc_data[ch]['physio']
        patho_vals = auc_data[ch]['patho']
        
        physio_mean = np.mean(physio_vals)
        patho_mean = np.mean(patho_vals)
        
        # Very flat bars (almost invisible)
        ax.bar(x[i] - width/2, physio_mean, width, color=PHYSIO_COLOR, alpha=0.12, edgecolor='none')
        ax.bar(x[i] + width/2, patho_mean, width, color=PATHO_COLOR, alpha=0.12, edgecolor='none')
        
        # Mean line only
        ax.hlines(physio_mean, x[i] - width + 0.02, x[i] - 0.02, color=PHYSIO_COLOR, linewidth=1.2)
        ax.hlines(patho_mean, x[i] + 0.02, x[i] + width - 0.02, color=PATHO_COLOR, linewidth=1.2)
        
        # Individual points (THE DATA)
        jitter_p = np.random.uniform(-0.06, 0.06, len(physio_vals))
        jitter_t = np.random.uniform(-0.06, 0.06, len(patho_vals))
        
        ax.scatter(np.full(len(physio_vals), x[i] - width/2) + jitter_p, physio_vals,
                  c=PHYSIO_COLOR, s=18, alpha=0.9, zorder=5, edgecolors='white', linewidth=0.3)
        ax.scatter(np.full(len(patho_vals), x[i] + width/2) + jitter_t, patho_vals,
                  c=PATHO_COLOR, s=18, alpha=0.9, zorder=5, edgecolors='white', linewidth=0.3)
    
    # Group labels
    ymax = ax.get_ylim()[1]
    ax.text(0.5, ymax * 0.97, 'Piezo', ha='center', fontsize=6, fontweight='bold', color='#555')
    ax.text(2.5, ymax * 0.97, 'TRP', ha='center', fontsize=6, fontweight='bold', color='#555')
    
    # Subtle separator
    ax.axvline(x=1.5, color='gray', linestyle=':', linewidth=0.3, alpha=0.3)
    
    ax.set_ylabel('Total charge (mA·ms/cm²)')
    ax.set_xticks(x)
    ax.set_xticklabels([CHANNEL_LABELS[ch] for ch in channels], fontsize=6)
    ax.set_ylim(0, None)
    
    # Text legend
    ax.text(0.97, 0.97, 'Physiology', color=PHYSIO_COLOR, fontsize=5, 
           transform=ax.transAxes, ha='right', va='top', fontweight='bold')
    ax.text(0.97, 0.90, 'Pathology', color=PATHO_COLOR, fontsize=5, 
           transform=ax.transAxes, ha='right', va='top', fontweight='bold')
    
    ax.text(-0.06, 1.02, 'd', transform=ax.transAxes, fontsize=9, fontweight='bold')

# =============================================================================
# PANEL E: Kinetics Fingerprint (SUPPLEMENTARY)
# =============================================================================

def create_panel_E(ax, data):
    """
    Panel E: Kinetics fingerprint - clean scatter.
    Single legend, jittered points, clean log ticks.
    """
    channels = ['piezo1', 'piezo2', 'trpa1', 'trpv4']
    np.random.seed(42)
    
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
                ttp = max(t[peak_idx], 0.5)
                peak = max(abs_current[peak_idx], 0.01)
                
                ttp_list.append(ttp)
                peak_list.append(peak)
            
            if ttp_list:
                # X-jitter to avoid stacking
                jitter = np.random.uniform(0.80, 1.20, len(ttp_list))
                ttp_jittered = np.array(ttp_list) * jitter
                
                ax.scatter(ttp_jittered, peak_list, marker=marker, c=color, 
                          s=25, alpha=0.85, edgecolors='white', linewidth=0.4)
    
    ax.set_xlabel('Time to peak (ms)')
    ax.set_ylabel('|I$_{peak}$| (mA/cm²)')
    ax.set_xscale('log')
    ax.set_yscale('log')
    
    # Clean ticks
    ax.set_xticks([1, 10, 100, 1000])
    ax.set_xticklabels(['1', '10', '100', '1000'])
    ax.set_yticks([0.1, 1, 10])
    ax.set_yticklabels(['0.1', '1', '10'])
    
    # Single compact legend
    legend_elements = [
        Line2D([0], [0], marker='o', color='gray', linestyle='None', markersize=4, label='Piezo1'),
        Line2D([0], [0], marker='s', color='gray', linestyle='None', markersize=4, label='Piezo2'),
        Line2D([0], [0], marker='^', color='gray', linestyle='None', markersize=4, label='TRPA1'),
        Line2D([0], [0], marker='D', color='gray', linestyle='None', markersize=4, label='TRPV4'),
    ]
    ax.legend(handles=legend_elements, loc='lower left', fontsize=5, frameon=False,
             handletextpad=0.2, labelspacing=0.3, borderpad=0.3)
    
    # Color as text
    ax.text(0.97, 0.97, 'Physiology', color=PHYSIO_COLOR, fontsize=5, 
           transform=ax.transAxes, ha='right', va='top', fontweight='bold')
    ax.text(0.97, 0.89, 'Pathology', color=PATHO_COLOR, fontsize=5, 
           transform=ax.transAxes, ha='right', va='top', fontweight='bold')
    
    ax.text(-0.10, 1.02, 'e', transform=ax.transAxes, fontsize=9, fontweight='bold')

# =============================================================================
# MAIN
# =============================================================================

def create_all_panels():
    """Generate all panels and combined figures."""
    
    print("Loading data...")
    data = load_all_data()
    
    for ch in ['piezo1', 'piezo2', 'trpa1', 'trpv4']:
        print(f"  {ch}: {len(data[ch]['physio'])} physio, {len(data[ch]['patho'])} patho")
    
    output_dir = Path(".")
    
    # === Individual panels ===
    print("\nCreating individual panels...")
    
    # Panel B
    fig, ax = plt.subplots(figsize=(3.0, 2.0))
    create_panel_B(ax, data)
    plt.tight_layout()
    plt.savefig(output_dir / "Panel_B.png", dpi=300, bbox_inches='tight', facecolor='white')
    plt.savefig(output_dir / "Panel_B.pdf", bbox_inches='tight', facecolor='white')
    plt.close()
    print("  ✓ Panel_B")
    
    # Panel C
    fig, ax = plt.subplots(figsize=(3.0, 2.2))
    create_panel_C(ax, data)
    plt.tight_layout()
    plt.savefig(output_dir / "Panel_C.png", dpi=300, bbox_inches='tight', facecolor='white')
    plt.savefig(output_dir / "Panel_C.pdf", bbox_inches='tight', facecolor='white')
    plt.close()
    print("  ✓ Panel_C")
    
    # Panel D
    fig, ax = plt.subplots(figsize=(3.2, 2.2))
    create_panel_D(ax, data)
    plt.tight_layout()
    plt.savefig(output_dir / "Panel_D.png", dpi=300, bbox_inches='tight', facecolor='white')
    plt.savefig(output_dir / "Panel_D.pdf", bbox_inches='tight', facecolor='white')
    plt.close()
    print("  ✓ Panel_D")
    
    # Panel E (supplementary)
    fig, ax = plt.subplots(figsize=(2.8, 2.4))
    create_panel_E(ax, data)
    plt.tight_layout()
    plt.savefig(output_dir / "Panel_E_Supplementary.png", dpi=300, bbox_inches='tight', facecolor='white')
    plt.savefig(output_dir / "Panel_E_Supplementary.pdf", bbox_inches='tight', facecolor='white')
    plt.close()
    print("  ✓ Panel_E (Supplementary)")
    
    # === HERO FIGURE: 3 panels (B, C, D) ===
    print("\nCreating HERO figure (3 panels)...")
    
    fig = plt.figure(figsize=(7.0, 4.5))
    
    # Layout: Top row B+C, Bottom row D (wide)
    ax1 = fig.add_axes([0.07, 0.54, 0.42, 0.40])   # B
    ax2 = fig.add_axes([0.56, 0.54, 0.42, 0.40])   # C
    ax3 = fig.add_axes([0.07, 0.08, 0.91, 0.38])   # D
    
    create_panel_B(ax1, data)
    create_panel_C(ax2, data)
    create_panel_D(ax3, data)
    
    plt.savefig(output_dir / "Figure_Main.png", dpi=300, bbox_inches='tight', facecolor='white')
    plt.savefig(output_dir / "Figure_Main.pdf", bbox_inches='tight', facecolor='white')
    plt.close()
    print("  ✓ Figure_Main (B, C, D)")
    
    # === FULL FIGURE: 4 panels (B, C, D, E) ===
    print("\nCreating FULL figure (4 panels)...")
    
    fig = plt.figure(figsize=(7.0, 5.5))
    
    ax1 = fig.add_axes([0.07, 0.58, 0.42, 0.36])   # B
    ax2 = fig.add_axes([0.56, 0.58, 0.42, 0.36])   # C
    ax3 = fig.add_axes([0.07, 0.08, 0.42, 0.40])   # D
    ax4 = fig.add_axes([0.56, 0.08, 0.42, 0.40])   # E
    
    create_panel_B(ax1, data)
    create_panel_C(ax2, data)
    create_panel_D(ax3, data)
    create_panel_E(ax4, data)
    
    plt.savefig(output_dir / "Figure_Full.png", dpi=300, bbox_inches='tight', facecolor='white')
    plt.savefig(output_dir / "Figure_Full.pdf", bbox_inches='tight', facecolor='white')
    plt.close()
    print("  ✓ Figure_Full (B, C, D, E)")
    
    print("\n" + "="*55)
    print("ALL PANELS CREATED SUCCESSFULLY")
    print("="*55)
    print("\nFiles:")
    print("  • Panel_B.png/pdf     - Stimulus timeline (graphic)")
    print("  • Panel_C.png/pdf     - TRP fraction (hero)")
    print("  • Panel_D.png/pdf     - Integrated response (hero)")
    print("  • Panel_E_Supplementary.png/pdf - Kinetics")
    print("  • Figure_Main.png/pdf - 3-panel main figure")
    print("  • Figure_Full.png/pdf - 4-panel complete figure")
    print("="*55)

if __name__ == "__main__":
    create_all_panels()