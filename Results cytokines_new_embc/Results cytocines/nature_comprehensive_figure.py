#!/usr/bin/env python3
"""
===============================================================================
COMPREHENSIVE FIGURE FOR NATURE
===============================================================================
Multi-panel figure combining:
- Cytokine dynamics (time-courses)
- Signaling molecules
- Morphological parameters
- Summary statistics
===============================================================================
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.patches import Patch
from scipy import stats
import os
import string

# =============================================================================
# OUTPUT DIRECTORY
# =============================================================================

OUTPUT_DIR = 'C:/Users/xrysa/msglia1-main/Results cytocines/figures'

# =============================================================================
# NATURE STYLE
# =============================================================================

def setup_nature_style():
    plt.rcParams.update({
        'font.family': 'sans-serif',
        'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'],
        'font.size': 7,
        'axes.titlesize': 8,
        'axes.labelsize': 7,
        'xtick.labelsize': 6,
        'ytick.labelsize': 6,
        'legend.fontsize': 6,
        'axes.linewidth': 0.5,
        'xtick.major.width': 0.5,
        'ytick.major.width': 0.5,
        'xtick.major.size': 2,
        'ytick.major.size': 2,
        'lines.linewidth': 1.0,
        'figure.dpi': 300,
        'savefig.dpi': 300,
        'axes.spines.top': False,
        'axes.spines.right': False,
    })

COLORS = {
    'pathological': '#E64B35',
    'physiological': '#4DBBD5',
    'path_light': '#E64B3550',
    'phys_light': '#4DBBD550',
}

# =============================================================================
# DATA PATHS
# =============================================================================

CYTOKINE_CONFIG = {
    'pathological': [
        {
            'IL1b': 'C:/Users/xrysa/msglia1-main/Results cytocines/m23_tsirka/2500ms/IL1b_dynamics real time 300.09 s.txt',
            'IL6': 'C:/Users/xrysa/msglia1-main/Results cytocines/m23_tsirka/2500ms/IL6_dynamics real 62.18s.txt',
            'TNFa': 'C:/Users/xrysa/msglia1-main/Results cytocines/m23_tsirka/2500ms/TNFa_dynamics real time 73.14.txt',
        },
        {
            'IL1b': 'C:/Users/xrysa/msglia1-main/Results cytocines/m30_tsirka/2500ms/IL1b_dynamics_real 136.54s.txt',
            'IL6': 'C:/Users/xrysa/msglia1-main/Results cytocines/m30_tsirka/2500ms/IL6_dynamics real 26.36s.txt',
            'TNFa': 'C:/Users/xrysa/msglia1-main/Results cytocines/m30_tsirka/2500ms/TNFa_dynamics real 34.62s.txt',
        },
        {
            'IL1b': 'C:/Users/xrysa/msglia1-main/Results cytocines/m32_tsirka/2500ms/IL1b_dynamics 203.84s.txt',
            'IL6': 'C:/Users/xrysa/msglia1-main/Results cytocines/m32_tsirka/2500ms/IL6_dynamics 32.51s.txt',
            'TNFa': 'C:/Users/xrysa/msglia1-main/Results cytocines/m32_tsirka/2500ms/TNFa_dynamics real 45.92s.txt',
        },
    ],
    'physiological': [
        {
            'IL1b': 'C:/Users/xrysa/msglia1-main/Results cytocines/ohgomori 15/2500ms/IL1b_dynamics 2685.8s.txt',
            'IL6': 'C:/Users/xrysa/msglia1-main/Results cytocines/ohgomori 15/2500ms/IL6_dynamics 448.47s.txt',
            'TNFa': 'C:/Users/xrysa/msglia1-main/Results cytocines/ohgomori 15/2500ms/TNFa_dynamics 290.98s.txt',
        },
        {
            'IL1b': 'C:/Users/xrysa/msglia1-main/Results cytocines/ohgomori 100.1/2500ms/IL1b_dynamics real 3008.4s.txt',
            'IL6': 'C:/Users/xrysa/msglia1-main/Results cytocines/ohgomori 100.1/2500ms/IL6_dynamics 565.93s.txt',
            'TNFa': 'C:/Users/xrysa/msglia1-main/Results cytocines/ohgomori 100.1/2500ms/TNFa_dynamics real 685.33s.txt',
        },
        {
            'IL1b': 'C:/Users/xrysa/msglia1-main/Results cytocines/ohgomori 100.6/2500ms/IL1b_dynamics 2780.5s.txt',
            'IL6': 'C:/Users/xrysa/msglia1-main/Results cytocines/ohgomori 100.6/2500ms/IL6_dynamics 933.6s.txt',
            'TNFa': 'C:/Users/xrysa/msglia1-main/Results cytocines/ohgomori 100.6/2500ms/TNFa_dynamics 520.38s.txt',
        },
    ],
}

GEOMETRY_FILES = {
    'pathological': [
        'C:/Users/xrysa/msglia1-main/Results cytocines/m23_tsirka/VolumFraction.txt',
        'C:/Users/xrysa/msglia1-main/Results cytocines/m30_tsirka/VolumFraction.txt',
        'C:/Users/xrysa/msglia1-main/Results cytocines/m32_tsirka/VolumFraction.txt',
    ],
    'physiological': [
        'C:/Users/xrysa/msglia1-main/Results cytocines/ohgomori 15/VolumFraction.txt',
        'C:/Users/xrysa/msglia1-main/Results cytocines/ohgomori 100.1/VolumFraction.txt',
        'C:/Users/xrysa/msglia1-main/Results cytocines/ohgomori 100.6/VolumFraction.txt',
    ],
}

# Column indices
COL_MAP = {
    'IL1b': {'IL1b': 3, 'Inflammasome': 4, 'IL10': 5, 'TGFb': 6},
    'IL6': {'IL6': 2, 'IL10': 3, 'STAT3': 4},
    'TNFa': {'TNFa': 2, 'IL10': 3, 'TGFb': 4, 'NFkB': 5},
}

# =============================================================================
# DATA LOADING
# =============================================================================

def load_cytokine_data(config):
    """Load all cytokine time-course data."""
    all_data = {}
    
    for group in ['pathological', 'physiological']:
        all_data[group] = []
        
        for cell_files in config[group]:
            cell_data = {}
            for file_type, filepath in cell_files.items():
                if os.path.exists(filepath):
                    try:
                        data = np.loadtxt(filepath)
                        cell_data[file_type] = data
                    except:
                        pass
            if cell_data:
                all_data[group].append(cell_data)
    
    return all_data

def load_geometry_file(filepath):
    """Load geometry file with multi-block support."""
    try:
        data_rows = []
        with open(filepath, 'r') as f:
            for line in f:
                line = line.strip()
                if not line or line.startswith('L'):
                    continue
                try:
                    parts = line.split()
                    values = [float(p) for p in parts]
                    if len(values) >= 5:
                        data_rows.append(values[:5])
                except:
                    continue
        
        if not data_rows:
            return None
        
        data = np.array(data_rows)
        return {
            'total_volume': np.sum(data[:, 2]),
            'total_surface': np.sum(data[:, 3]),
            'max_sv_ratio': np.max(data[:, 4]),
            'mean_sv_ratio': np.mean(data[:, 4]),
            'max_distance': np.max(data[:, 0]),
        }
    except:
        return None

def load_geometry_data(config):
    """Load all geometry data."""
    all_data = {}
    
    for group in ['pathological', 'physiological']:
        all_data[group] = []
        for filepath in config[group]:
            geom = load_geometry_file(filepath)
            if geom:
                all_data[group].append(geom)
    
    return all_data

def get_time_course(cytokine_data, group, file_type, col_idx):
    """Extract and interpolate time courses for a group."""
    time_arrays = []
    value_arrays = []
    
    for cell_data in cytokine_data[group]:
        if file_type in cell_data:
            data = cell_data[file_type]
            if col_idx < data.shape[1]:
                time_arrays.append(data[:, 0])
                value_arrays.append(data[:, col_idx])
    
    if not time_arrays:
        return None, None, None
    
    # Interpolate to common time
    min_time = max(t[0] for t in time_arrays)
    max_time = min(t[-1] for t in time_arrays)
    common_time = np.linspace(min_time, max_time, 1000)
    
    interpolated = []
    for time, values in zip(time_arrays, value_arrays):
        interp_values = np.interp(common_time, time, values)
        interpolated.append(interp_values)
    
    interpolated = np.array(interpolated)
    mean = np.mean(interpolated, axis=0)
    sem = np.std(interpolated, axis=0) / np.sqrt(len(interpolated))
    
    # ── ΠΡΟΣΘΗΚΗ BASELINE 500ms ──────────────────────────────
    n_base = 100
    dt = (common_time[1] - common_time[0])
    t_base = np.linspace(0, 500 - dt, n_base)          # 0→500ms
    t_shifted = common_time + 500                        # data starts at 500ms
    z = np.zeros(n_base)

    common_time = np.concatenate([t_base, t_shifted])
    mean        = np.concatenate([z,      mean])
    sem         = np.concatenate([z,      sem])
    # ─────────────────────────────────────────────────────────

    return common_time / 1000, mean, sem  # Convert to seconds

def get_peak_values(cytokine_data, file_type, col_idx):
    """Get peak values for each group."""
    peaks = {'pathological': [], 'physiological': []}
    
    for group in peaks.keys():
        for cell_data in cytokine_data[group]:
            if file_type in cell_data:
                data = cell_data[file_type]
                if col_idx < data.shape[1]:
                    peaks[group].append(np.max(data[:, col_idx]))
    
    return peaks

# =============================================================================
# PLOTTING FUNCTIONS
# =============================================================================

def add_panel_label(ax, label, x=-0.15, y=1.1):
    """Add panel label (A, B, C, etc.)"""
    ax.text(x, y, label, transform=ax.transAxes, fontsize=10, 
            fontweight='bold', va='top', ha='left')

def plot_time_course(ax, cytokine_data, file_type, col_idx, title, ylabel='Concentration'):
    """Plot time course with mean ± SEM."""
    for group, color in [('pathological', COLORS['pathological']), 
                         ('physiological', COLORS['physiological'])]:
        time, mean, sem = get_time_course(cytokine_data, group, file_type, col_idx)
        if time is not None:
            ax.plot(time, mean, color=color, linewidth=1.0)
            ax.fill_between(time, mean - sem, mean + sem, color=color, alpha=0.2, linewidth=0)
    
    ax.set_xlabel('Time (s)')
    ax.set_ylabel(ylabel)
    ax.set_title(title, fontsize=8, fontweight='bold')
    ax.ticklabel_format(style='scientific', axis='y', scilimits=(0,0))

def plot_bar_comparison(ax, data_dict, ylabel, show_stats=True):
    """Plot bar comparison between groups."""
    path_data = np.array(data_dict['pathological'])
    phys_data = np.array(data_dict['physiological'])
    
    x = [0, 1]
    means = [np.mean(path_data), np.mean(phys_data)]
    sems = [np.std(path_data)/np.sqrt(len(path_data)) if len(path_data) > 1 else 0,
            np.std(phys_data)/np.sqrt(len(phys_data)) if len(phys_data) > 1 else 0]
    
    bars = ax.bar(x, means, yerr=sems, capsize=2, width=0.6,
                 color=[COLORS['pathological'], COLORS['physiological']],
                 edgecolor='black', linewidth=0.5, alpha=0.8)
    
    # Individual points
    jitter = 0.12
    ax.scatter(np.random.uniform(-jitter, jitter, len(path_data)), 
              path_data, color='black', s=15, zorder=5, alpha=0.7)
    ax.scatter(1 + np.random.uniform(-jitter, jitter, len(phys_data)), 
              phys_data, color='black', s=15, zorder=5, alpha=0.7)
    
    ax.set_xticks(x)
    ax.set_xticklabels(['Path', 'Phys'])
    ax.set_ylabel(ylabel)
    
    # Statistics
    if show_stats and len(path_data) >= 2 and len(phys_data) >= 2:
        try:
            _, p = stats.mannwhitneyu(path_data, phys_data)
            sig = '***' if p < 0.001 else '**' if p < 0.01 else '*' if p < 0.05 else 'ns'
            y_max = max(max(path_data), max(phys_data)) * 1.15
            ax.plot([0, 0, 1, 1], [y_max*0.95, y_max, y_max, y_max*0.95], 'k-', lw=0.5)
            ax.text(0.5, y_max * 1.02, sig, ha='center', fontsize=7)
        except:
            pass

def create_comprehensive_figure(cytokine_data, geometry_data, output_dir):
    """Create the main comprehensive figure."""
    setup_nature_style()
    
    # Figure size: Nature double column (183mm = 7.2in)
    fig = plt.figure(figsize=(7.2, 8))
    
    # Create grid: 4 rows
    # Row 1: Time courses (IL-1β, IL-6, TNF-α) 
    # Row 2: Signaling (NF-κB, STAT3, Inflammasome)
    # Row 3: Peak comparisons (bar plots)
    # Row 4: Morphology comparisons
    
    gs = gridspec.GridSpec(4, 3, figure=fig, hspace=0.45, wspace=0.35,
                          height_ratios=[1, 1, 0.9, 0.9])
    
    # === ROW 1: Pro-inflammatory cytokines time courses ===
    ax_il1b = fig.add_subplot(gs[0, 0])
    plot_time_course(ax_il1b, cytokine_data, 'IL1b', 3, 'IL-1β')
    add_panel_label(ax_il1b, 'A')
    
    ax_il6 = fig.add_subplot(gs[0, 1])
    plot_time_course(ax_il6, cytokine_data, 'IL6', 2, 'IL-6')
    add_panel_label(ax_il6, 'B')
    
    ax_tnfa = fig.add_subplot(gs[0, 2])
    plot_time_course(ax_tnfa, cytokine_data, 'TNFa', 2, 'TNF-α')
    add_panel_label(ax_tnfa, 'C')
    
    # Add legend to first plot
    ax_il1b.plot([], [], color=COLORS['pathological'], label='Pathological')
    ax_il1b.plot([], [], color=COLORS['physiological'], label='Physiological')
    ax_il1b.legend(frameon=False, loc='upper right', fontsize=6)
    
    # === ROW 2: Signaling molecules time courses ===
    ax_nfkb = fig.add_subplot(gs[1, 0])
    plot_time_course(ax_nfkb, cytokine_data, 'TNFa', 5, 'NF-κB', ylabel='Activity')
    add_panel_label(ax_nfkb, 'D')
    
    ax_stat3 = fig.add_subplot(gs[1, 1])
    plot_time_course(ax_stat3, cytokine_data, 'IL6', 4, 'STAT3', ylabel='Activity')
    add_panel_label(ax_stat3, 'E')
    
    ax_inflam = fig.add_subplot(gs[1, 2])
    plot_time_course(ax_inflam, cytokine_data, 'IL1b', 4, 'Inflammasome', ylabel='Activity')
    add_panel_label(ax_inflam, 'F')
    
    # === ROW 3: Peak value comparisons ===
    ax_peak_il1b = fig.add_subplot(gs[2, 0])
    peaks = get_peak_values(cytokine_data, 'IL1b', 3)
    plot_bar_comparison(ax_peak_il1b, peaks, 'IL-1β Peak')
    add_panel_label(ax_peak_il1b, 'G')
    ax_peak_il1b.ticklabel_format(style='scientific', axis='y', scilimits=(0,0))
    
    ax_peak_il6 = fig.add_subplot(gs[2, 1])
    peaks = get_peak_values(cytokine_data, 'IL6', 2)
    plot_bar_comparison(ax_peak_il6, peaks, 'IL-6 Peak')
    add_panel_label(ax_peak_il6, 'H')
    ax_peak_il6.ticklabel_format(style='scientific', axis='y', scilimits=(0,0))
    
    ax_peak_tnfa = fig.add_subplot(gs[2, 2])
    peaks = get_peak_values(cytokine_data, 'TNFa', 2)
    plot_bar_comparison(ax_peak_tnfa, peaks, 'TNF-α Peak')
    add_panel_label(ax_peak_tnfa, 'I')
    ax_peak_tnfa.ticklabel_format(style='scientific', axis='y', scilimits=(0,0))
    
    # === ROW 4: Morphology comparisons ===
    geom_params = [
        ('total_surface', 'Surface (μm²)'),
        ('max_sv_ratio', 'S/V Ratio'),
        ('max_distance', 'Max Distance (μm)'),
    ]
    
    for idx, (param, label) in enumerate(geom_params):
        ax = fig.add_subplot(gs[3, idx])
        
        data_dict = {
            'pathological': [g[param] for g in geometry_data['pathological'] if param in g],
            'physiological': [g[param] for g in geometry_data['physiological'] if param in g],
        }
        
        if data_dict['pathological'] and data_dict['physiological']:
            plot_bar_comparison(ax, data_dict, label)
        
        add_panel_label(ax, string.ascii_uppercase[9 + idx])  # J, K, L
    
    plt.savefig(os.path.join(output_dir, 'Figure_Comprehensive.pdf'), format='pdf', bbox_inches='tight')
    plt.savefig(os.path.join(output_dir, 'Figure_Comprehensive.png'), dpi=300, bbox_inches='tight')
    plt.close()

def create_summary_figure(cytokine_data, geometry_data, output_dir):
    """Create a cleaner summary figure focusing on key findings."""
    setup_nature_style()
    
    fig = plt.figure(figsize=(7.2, 5.5))
    
    # 3 rows x 4 columns
    gs = gridspec.GridSpec(3, 4, figure=fig, hspace=0.5, wspace=0.4,
                          height_ratios=[1.2, 1, 1])
    
    # === TOP ROW: Main cytokines time courses (spans full width) ===
    cytokines = [
        ('IL1b', 3, 'IL-1β'),
        ('IL6', 2, 'IL-6'),
        ('TNFa', 2, 'TNF-α'),
        ('IL6', 4, 'STAT3'),
    ]
    
    for idx, (file_type, col, title) in enumerate(cytokines):
        ax = fig.add_subplot(gs[0, idx])
        ylabel = 'Activity' if title == 'STAT3' else 'Concentration'
        plot_time_course(ax, cytokine_data, file_type, col, title, ylabel)
        add_panel_label(ax, string.ascii_uppercase[idx])
        
        if idx == 0:
            ax.plot([], [], color=COLORS['pathological'], label='Pathological')
            ax.plot([], [], color=COLORS['physiological'], label='Physiological')
            ax.legend(frameon=False, loc='upper right', fontsize=5)
    
    # === MIDDLE ROW: Peak comparisons ===
    peak_params = [
        ('IL1b', 3, 'IL-1β Peak'),
        ('IL6', 2, 'IL-6 Peak'),
        ('TNFa', 2, 'TNF-α Peak'),
        ('IL6', 4, 'STAT3 Peak'),
    ]
    
    for idx, (file_type, col, label) in enumerate(peak_params):
        ax = fig.add_subplot(gs[1, idx])
        peaks = get_peak_values(cytokine_data, file_type, col)
        plot_bar_comparison(ax, peaks, label)
        add_panel_label(ax, string.ascii_uppercase[4 + idx])
        if 'STAT3' not in label:
            ax.ticklabel_format(style='scientific', axis='y', scilimits=(0,0))
    
    # === BOTTOM ROW: Morphology ===
    geom_params = [
        ('total_surface', 'Surface (μm²)'),
        ('total_volume', 'Volume (μm³)'),
        ('max_sv_ratio', 'S/V Ratio'),
        ('max_distance', 'Extent (μm)'),
    ]
    
    for idx, (param, label) in enumerate(geom_params):
        ax = fig.add_subplot(gs[2, idx])
        
        data_dict = {
            'pathological': [g[param] for g in geometry_data['pathological'] if param in g],
            'physiological': [g[param] for g in geometry_data['physiological'] if param in g],
        }
        
        if data_dict['pathological'] and data_dict['physiological']:
            plot_bar_comparison(ax, data_dict, label)
        
        add_panel_label(ax, string.ascii_uppercase[8 + idx])
    
    plt.savefig(os.path.join(output_dir, 'Figure_Summary.pdf'), format='pdf', bbox_inches='tight')
    plt.savefig(os.path.join(output_dir, 'Figure_Summary.png'), dpi=300, bbox_inches='tight')
    plt.close()

# =============================================================================
# MAIN
# =============================================================================

def run_analysis():
    print("\n" + "=" * 60)
    print("CREATING COMPREHENSIVE NATURE FIGURES")
    print("=" * 60)
    
    os.makedirs(OUTPUT_DIR, exist_ok=True)
    
    # Load data
    print("\nLoading data...")
    cytokine_data = load_cytokine_data(CYTOKINE_CONFIG)
    geometry_data = load_geometry_data(GEOMETRY_FILES)
    
    print(f"  Cytokines: {len(cytokine_data['pathological'])} path, {len(cytokine_data['physiological'])} phys")
    print(f"  Geometry: {len(geometry_data['pathological'])} path, {len(geometry_data['physiological'])} phys")
    
    # Create figures
    print("\nCreating figures...")
    
    create_comprehensive_figure(cytokine_data, geometry_data, OUTPUT_DIR)
    print("  ✓ Figure_Comprehensive.pdf (4 rows, full analysis)")
    
    create_summary_figure(cytokine_data, geometry_data, OUTPUT_DIR)
    print("  ✓ Figure_Summary.pdf (3 rows, key findings)")
    
    print("\n" + "=" * 60)
    print(f"All figures saved to: {OUTPUT_DIR}")
    print("=" * 60)

if __name__ == "__main__":
    run_analysis()
