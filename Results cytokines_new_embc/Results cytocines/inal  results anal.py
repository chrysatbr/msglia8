#!/usr/bin/env python3
"""
===============================================================================
COMPREHENSIVE RESULTS ANALYSIS - ROBUST VERSION
===============================================================================
"""

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
from scipy import stats
import os

# =============================================================================
# DATA CONFIGURATION
# =============================================================================

OUTPUT_DIR = 'C:/Users/tsimp/msglia1-main/Results cytocines/figures'

DATA_CONFIG = {
    'pathological': [
        {'name': 'm23', 'results': 'C:/Users/tsimp/msglia1-main/Results cytocines/m23_tsirka/results 2500 ms.txt', 'real_time': 300.09},
        {'name': 'm30', 'results': 'C:/Users/tsimp/msglia1-main/Results cytocines/m30_tsirka/results real 192.75s.txt', 'real_time': 192.75},
        {'name': 'm32', 'results': 'C:/Users/tsimp/msglia1-main/Results cytocines/m32_tsirka/results 228.16.txt', 'real_time': 228.16},
    ],
    'physiological': [
        {'name': 'ohg15', 'results': 'C:/Users/tsimp/msglia1-main/Results cytocines/ohgomori 15/results 3193s.txt', 'real_time': 3193},
        {'name': 'ohg100.1', 'results': 'C:/Users/tsimp/msglia1-main/Results cytocines/ohgomori 100.1/results_real 3984.5s.txt', 'real_time': 3984.5},
        {'name': 'ohg100.6', 'results': 'C:/Users/tsimp/msglia1-main/Results cytocines/ohgomori 100.6/results 5669.1s.txt', 'real_time': 5669.1},
    ],
}

COLUMNS = {
    'time': 0, 'Ca_dend': 1, 'K_dend': 2, 'Na_dend': 3, 'voltage': 4,
    'IL1b_dend': 5, 'IL6_dend': 6, 'TNFa_dend': 7,
    'IL1b_soma': 8, 'IL6_soma': 9, 'TNFa_soma': 10,
}

COLORS = {'pathological': '#E64B35', 'physiological': '#4DBBD5'}

# =============================================================================
# ROBUST FILE LOADING
# =============================================================================

def load_results(filepath):
    """Load results file - ROBUST version that handles multi-block files."""
    if not os.path.exists(filepath):
        print(f"  File not found: {filepath}")
        return None
    
    rows = []
    with open(filepath, 'r', encoding='utf-8', errors='ignore') as f:
        lines = f.readlines()
    
    # Skip first 3 header lines
    data_lines = lines[3:]
    
    for i, line in enumerate(data_lines):
        # Stop after 2501 rows or if we hit a new header
        if i >= 2501:
            break
        
        line = line.strip()
        if not line:
            continue
        
        # Skip lines that start with text (headers)
        if line[0].isalpha():
            break
        
        try:
            parts = line.split()
            if len(parts) >= 11:
                row = [float(x) for x in parts[:11]]
                rows.append(row)
        except ValueError:
            # Skip lines that can't be parsed
            continue
    
    if rows:
        print(f"  Loaded {len(rows)} rows from {os.path.basename(filepath)}")
        return np.array(rows)
    else:
        print(f"  No valid data rows found in {os.path.basename(filepath)}")
        return None

def get_all_cells():
    """Get flat list of all cells with their data."""
    cells = []
    for group in ['pathological', 'physiological']:
        for cell in DATA_CONFIG[group]:
            data = load_results(cell['results'])
            if data is not None:
                cells.append({
                    'name': cell['name'],
                    'group': group,
                    'data': data,
                    'real_time': cell['real_time'],
                })
    return cells

def setup_style():
    plt.rcParams.update({
        'font.family': 'sans-serif',
        'font.sans-serif': ['Arial', 'Helvetica'],
        'font.size': 8,
        'axes.titlesize': 10,
        'axes.labelsize': 9,
        'axes.linewidth': 0.8,
        'lines.linewidth': 1.2,
        'figure.dpi': 300,
        'axes.spines.top': False,
        'axes.spines.right': False,
    })

# =============================================================================
# FIGURE 1: SOMA vs DENDRITE
# =============================================================================

def create_soma_dendrite_figure():
    setup_style()
    os.makedirs(OUTPUT_DIR, exist_ok=True)
    
    cells = get_all_cells()
    if not cells:
        print("  No data found!")
        return
    
    fig, axes = plt.subplots(2, 3, figsize=(12, 8))
    
    cytokines = [
        ('IL1b', 'IL-1β', COLUMNS['IL1b_dend'], COLUMNS['IL1b_soma']),
        ('IL6', 'IL-6', COLUMNS['IL6_dend'], COLUMNS['IL6_soma']),
        ('TNFa', 'TNF-α', COLUMNS['TNFa_dend'], COLUMNS['TNFa_soma']),
    ]
    
    # Row 1: Time courses
    for idx, (_, cyt_name, dend_col, soma_col) in enumerate(cytokines):
        ax = axes[0, idx]
        
        for cell in cells:
            color = COLORS[cell['group']]
            data = cell['data']
            time_pct = np.linspace(0, 100, len(data))
            
            ax.plot(time_pct, data[:, soma_col], color=color, linestyle='-', 
                   linewidth=1.2, alpha=0.8, label=f"{cell['name']} soma")
            ax.plot(time_pct, data[:, dend_col], color=color, linestyle='--', 
                   linewidth=1.0, alpha=0.5)
        
        ax.set_xlabel('Normalized Time (%)')
        ax.set_ylabel(f'{cyt_name} Concentration')
        ax.set_title(f'{cyt_name}: Soma (—) vs Dendrite (--)', fontweight='bold')
        ax.ticklabel_format(style='scientific', axis='y', scilimits=(0,0))
    
    # Row 2: Soma/Dendrite ratio bar chart
    for idx, (_, cyt_name, dend_col, soma_col) in enumerate(cytokines):
        ax = axes[1, idx]
        
        ratios, names, colors_list = [], [], []
        
        for cell in cells:
            data = cell['data']
            soma_peak = np.max(data[:, soma_col])
            dend_peak = np.max(data[:, dend_col])
            ratio = soma_peak / dend_peak if dend_peak > 0 else 0
            
            ratios.append(ratio)
            names.append(cell['name'])
            colors_list.append(COLORS[cell['group']])
        
        x = np.arange(len(names))
        ax.bar(x, ratios, color=colors_list, edgecolor='black', linewidth=0.5)
        ax.axhline(1, color='gray', linestyle='--', linewidth=1, alpha=0.5)
        ax.set_xticks(x)
        ax.set_xticklabels(names, rotation=45, ha='right')
        ax.set_ylabel('Soma/Dendrite Ratio')
        ax.set_title(f'{cyt_name} Distribution', fontweight='bold')
        
        for i, r in enumerate(ratios):
            ax.text(i, r + 0.05, f'{r:.2f}', ha='center', fontsize=7)
    
    fig.suptitle('Cytokine Production: Soma vs Dendrite', fontsize=12, fontweight='bold', y=1.02)
    
    legend_elements = [
        Patch(facecolor=COLORS['pathological'], label='Pathological'),
        Patch(facecolor=COLORS['physiological'], label='Physiological'),
    ]
    fig.legend(handles=legend_elements, loc='upper right', bbox_to_anchor=(0.99, 0.99), frameon=False)
    
    plt.tight_layout()
    
    out_file = os.path.join(OUTPUT_DIR, 'Figure_Soma_Dendrite.png')
    fig.savefig(out_file, dpi=300, bbox_inches='tight')
    fig.savefig(out_file.replace('.png', '.pdf'), bbox_inches='tight')
    plt.close()
    print(f"  Saved: {out_file}")

# =============================================================================
# FIGURE 2: IONIC DYNAMICS
# =============================================================================

def create_ionic_figure():
    setup_style()
    
    cells = get_all_cells()
    if not cells:
        print("  No data found!")
        return
    
    fig, axes = plt.subplots(2, 3, figsize=(12, 8))
    
    ions = [('Ca_dend', 'Ca²⁺', 'mM'), ('K_dend', 'K⁺', 'mM'), ('Na_dend', 'Na⁺', 'mM')]
    
    # Row 1: Time courses
    for idx, (col_key, ion_name, unit) in enumerate(ions):
        ax = axes[0, idx]
        col = COLUMNS[col_key]
        
        for group, color in [('pathological', COLORS['pathological']), 
                             ('physiological', COLORS['physiological'])]:
            
            all_traces = []
            for cell in cells:
                if cell['group'] == group:
                    trace = cell['data'][:, col]
                    x_new = np.linspace(0, 100, 500)
                    x_old = np.linspace(0, 100, len(trace))
                    all_traces.append(np.interp(x_new, x_old, trace))
            
            if all_traces:
                all_traces = np.array(all_traces)
                mean = np.mean(all_traces, axis=0)
                sem = np.std(all_traces, axis=0) / np.sqrt(len(all_traces))
                
                ax.plot(x_new, mean, color=color, linewidth=1.5, 
                       label=f'{group.capitalize()} (n={len(all_traces)})')
                ax.fill_between(x_new, mean-sem, mean+sem, color=color, alpha=0.2)
        
        ax.set_xlabel('Normalized Time (%)')
        ax.set_ylabel(f'{ion_name} ({unit})')
        ax.set_title(f'{ion_name} Dynamics', fontweight='bold')
        if idx == 0:
            ax.legend(fontsize=7, frameon=False)
    
    # Row 2: Statistics
    for idx, (col_key, ion_name, unit) in enumerate(ions):
        ax = axes[1, idx]
        col = COLUMNS[col_key]
        
        path_vals, phys_vals = [], []
        
        for cell in cells:
            data = cell['data']
            val = np.max(data[:, col]) if ion_name == 'Ca²⁺' else data[-1, col] - data[0, col]
            
            if cell['group'] == 'pathological':
                path_vals.append(val)
            else:
                phys_vals.append(val)
        
        # Dot plot
        for i, (vals, color) in enumerate([(path_vals, COLORS['pathological']), 
                                           (phys_vals, COLORS['physiological'])]):
            np.random.seed(42)
            jitter = np.random.uniform(-0.1, 0.1, len(vals))
            ax.scatter(i + jitter, vals, s=80, c=color, edgecolors='white', linewidths=1, zorder=5)
            mean = np.mean(vals)
            sem = np.std(vals) / np.sqrt(len(vals)) if len(vals) > 1 else 0
            ax.errorbar(i, mean, yerr=sem, fmt='_', color='black', markersize=20, capsize=5, linewidth=2, zorder=10)
        
        if path_vals and phys_vals:
            _, p = stats.mannwhitneyu(path_vals, phys_vals)
            sig = '***' if p < 0.001 else '**' if p < 0.01 else '*' if p < 0.05 else 'ns'
            y_max = max(max(path_vals), max(phys_vals))
            ax.text(0.5, y_max * 1.15, sig, ha='center', fontsize=12, fontweight='bold')
        
        ax.set_xticks([0, 1])
        ax.set_xticklabels(['Pathological', 'Physiological'])
        ylabel = f'{ion_name} Peak' if ion_name == 'Ca²⁺' else f'{ion_name} Change'
        ax.set_ylabel(f'{ylabel} ({unit})')
        ax.set_title(f'{ion_name} Comparison', fontweight='bold')
    
    fig.suptitle('Ionic Dynamics During LPS Stimulation', fontsize=12, fontweight='bold', y=1.02)
    plt.tight_layout()
    
    out_file = os.path.join(OUTPUT_DIR, 'Figure_Ionic_Dynamics.png')
    fig.savefig(out_file, dpi=300, bbox_inches='tight')
    fig.savefig(out_file.replace('.png', '.pdf'), bbox_inches='tight')
    plt.close()
    print(f"  Saved: {out_file}")

# =============================================================================
# FIGURE 3: VOLTAGE
# =============================================================================

def create_voltage_figure():
    setup_style()
    
    cells = get_all_cells()
    if not cells:
        print("  No data found!")
        return
    
    fig, axes = plt.subplots(1, 3, figsize=(12, 4))
    
    # Panel A: Voltage time course
    ax = axes[0]
    for group, color in [('pathological', COLORS['pathological']), 
                         ('physiological', COLORS['physiological'])]:
        all_traces = []
        for cell in cells:
            if cell['group'] == group:
                trace = cell['data'][:, COLUMNS['voltage']]
                x_new = np.linspace(0, 100, 500)
                x_old = np.linspace(0, 100, len(trace))
                all_traces.append(np.interp(x_new, x_old, trace))
        
        if all_traces:
            all_traces = np.array(all_traces)
            mean = np.mean(all_traces, axis=0)
            sem = np.std(all_traces, axis=0) / np.sqrt(len(all_traces))
            ax.plot(x_new, mean, color=color, linewidth=1.5, label=f'{group.capitalize()}')
            ax.fill_between(x_new, mean-sem, mean+sem, color=color, alpha=0.2)
    
    ax.set_xlabel('Normalized Time (%)')
    ax.set_ylabel('Membrane Voltage (mV)')
    ax.set_title('A. Voltage Dynamics', fontweight='bold')
    ax.legend(fontsize=8, frameon=False)
    
    # Panel B: Depolarization
    ax = axes[1]
    path_depol, phys_depol = [], []
    
    for cell in cells:
        v = cell['data'][:, COLUMNS['voltage']]
        depol = np.max(v) - v[0]
        if cell['group'] == 'pathological':
            path_depol.append(depol)
        else:
            phys_depol.append(depol)
    
    for i, (vals, color) in enumerate([(path_depol, COLORS['pathological']), 
                                       (phys_depol, COLORS['physiological'])]):
        np.random.seed(42)
        jitter = np.random.uniform(-0.1, 0.1, len(vals))
        ax.scatter(i + jitter, vals, s=100, c=color, edgecolors='black', linewidths=0.5, zorder=5)
        mean = np.mean(vals)
        sem = np.std(vals) / np.sqrt(len(vals)) if len(vals) > 1 else 0
        ax.errorbar(i, mean, yerr=sem, fmt='_', color='black', markersize=20, capsize=5, linewidth=2, zorder=10)
    
    ax.set_xticks([0, 1])
    ax.set_xticklabels(['Pathological', 'Physiological'])
    ax.set_ylabel('Depolarization (mV)')
    ax.set_title('B. Depolarization Magnitude', fontweight='bold')
    
    # Panel C: Voltage vs Cytokine
    ax = axes[2]
    v_changes, il1b_peaks = [], []
    
    for cell in cells:
        data = cell['data']
        v_change = np.max(data[:, COLUMNS['voltage']]) - data[0, COLUMNS['voltage']]
        il1b_peak = np.max(data[:, COLUMNS['IL1b_soma']])
        v_changes.append(v_change)
        il1b_peaks.append(il1b_peak)
        
        color = COLORS[cell['group']]
        ax.scatter(v_change, il1b_peak, s=100, c=color, edgecolors='black', linewidths=0.5)
        ax.annotate(cell['name'], (v_change, il1b_peak), fontsize=7, xytext=(3, 3), textcoords='offset points')
    
    r, p = stats.pearsonr(v_changes, il1b_peaks)
    z = np.polyfit(v_changes, il1b_peaks, 1)
    x_line = np.linspace(min(v_changes), max(v_changes), 100)
    ax.plot(x_line, np.poly1d(z)(x_line), '--', color='gray', linewidth=1, alpha=0.7)
    ax.text(0.05, 0.95, f'r = {r:.2f}\np = {p:.3f}', transform=ax.transAxes, fontsize=9, va='top', 
           bbox=dict(facecolor='white', alpha=0.8))
    
    ax.set_xlabel('Voltage Change (mV)')
    ax.set_ylabel('IL-1β Peak (soma)')
    ax.set_title('C. Voltage-Cytokine Correlation', fontweight='bold')
    ax.ticklabel_format(style='scientific', axis='y', scilimits=(0,0))
    
    fig.suptitle('Membrane Voltage Analysis', fontsize=12, fontweight='bold', y=1.05)
    plt.tight_layout()
    
    out_file = os.path.join(OUTPUT_DIR, 'Figure_Voltage_Analysis.png')
    fig.savefig(out_file, dpi=300, bbox_inches='tight')
    fig.savefig(out_file.replace('.png', '.pdf'), bbox_inches='tight')
    plt.close()
    print(f"  Saved: {out_file}")

# =============================================================================
# FIGURE 4: CALCIUM-CYTOKINE
# =============================================================================

def create_calcium_cytokine_figure():
    setup_style()
    
    cells = get_all_cells()
    if not cells:
        print("  No data found!")
        return
    
    fig, axes = plt.subplots(2, 3, figsize=(12, 8))
    
    cytokines = [('IL1b_soma', 'IL-1β'), ('IL6_soma', 'IL-6'), ('TNFa_soma', 'TNF-α')]
    
    # Row 1: Ca vs Cytokine scatter
    for idx, (cyt_col, cyt_name) in enumerate(cytokines):
        ax = axes[0, idx]
        ca_peaks, cyt_peaks = [], []
        
        for cell in cells:
            data = cell['data']
            ca_peak = np.max(data[:, COLUMNS['Ca_dend']])
            cyt_peak = np.max(data[:, COLUMNS[cyt_col]])
            ca_peaks.append(ca_peak)
            cyt_peaks.append(cyt_peak)
            
            color = COLORS[cell['group']]
            ax.scatter(ca_peak, cyt_peak, s=100, c=color, edgecolors='black', linewidths=0.5)
            ax.annotate(cell['name'], (ca_peak, cyt_peak), fontsize=6, xytext=(3, 3), textcoords='offset points')
        
        r, p = stats.pearsonr(ca_peaks, cyt_peaks)
        z = np.polyfit(ca_peaks, cyt_peaks, 1)
        x_line = np.linspace(min(ca_peaks), max(ca_peaks), 100)
        ax.plot(x_line, np.poly1d(z)(x_line), '--', color='gray', linewidth=1, alpha=0.7)
        ax.text(0.05, 0.95, f'r = {r:.2f}\np = {p:.3f}', transform=ax.transAxes, fontsize=8, va='top',
               bbox=dict(facecolor='white', alpha=0.8))
        
        ax.set_xlabel('Ca²⁺ Peak (mM)')
        ax.set_ylabel(f'{cyt_name} Peak')
        ax.set_title(f'Ca²⁺ → {cyt_name}', fontweight='bold')
        ax.ticklabel_format(style='scientific', axis='y', scilimits=(0,0))
    
    # Row 2, Panel D: Temporal coupling
    ax = axes[1, 0]
    for cell in cells:
        data = cell['data']
        ca_time = np.argmax(data[:, COLUMNS['Ca_dend']]) / len(data) * 100
        il1b_time = np.argmax(data[:, COLUMNS['IL1b_soma']]) / len(data) * 100
        
        color = COLORS[cell['group']]
        ax.scatter(ca_time, il1b_time, s=100, c=color, edgecolors='black', linewidths=0.5)
        ax.annotate(cell['name'], (ca_time, il1b_time), fontsize=7, xytext=(3, 3), textcoords='offset points')
    
    ax.plot([0, 100], [0, 100], '--', color='gray', linewidth=1, alpha=0.5)
    ax.set_xlabel('Ca²⁺ Time to Peak (%)')
    ax.set_ylabel('IL-1β Time to Peak (%)')
    ax.set_title('D. Temporal Coupling', fontweight='bold')
    
    # Row 2, Panel E: Response time
    ax = axes[1, 1]
    path_times = [c['real_time'] for c in cells if c['group'] == 'pathological']
    phys_times = [c['real_time'] for c in cells if c['group'] == 'physiological']
    
    for i, (vals, color) in enumerate([(path_times, COLORS['pathological']), 
                                       (phys_times, COLORS['physiological'])]):
        np.random.seed(42)
        jitter = np.random.uniform(-0.1, 0.1, len(vals))
        ax.scatter(i + jitter, vals, s=100, c=color, edgecolors='black', linewidths=0.5, zorder=5)
        mean = np.mean(vals)
        ax.plot([i-0.2, i+0.2], [mean, mean], color='black', linewidth=2, zorder=10)
    
    fold = np.mean(phys_times) / np.mean(path_times)
    ax.text(0.5, 0.95, f'Phys {fold:.0f}x slower', transform=ax.transAxes, ha='center', va='top', 
           fontsize=10, fontweight='bold', color='red')
    
    ax.set_xticks([0, 1])
    ax.set_xticklabels(['Pathological', 'Physiological'])
    ax.set_ylabel('Simulation Time (s)')
    ax.set_title('E. Response Time', fontweight='bold')
    
    # Row 2, Panel F: Legend
    axes[1, 2].axis('off')
    legend_elements = [
        Patch(facecolor=COLORS['pathological'], label='Pathological (n=3)'),
        Patch(facecolor=COLORS['physiological'], label='Physiological (n=3)'),
    ]
    axes[1, 2].legend(handles=legend_elements, loc='center', frameon=False, fontsize=10)
    
    stats_text = f"Key Findings:\n\n• Path response: {np.mean(path_times):.0f}s\n• Phys response: {np.mean(phys_times):.0f}s\n• Phys is {fold:.0f}x slower"
    axes[1, 2].text(0.5, 0.3, stats_text, transform=axes[1, 2].transAxes, fontsize=9, ha='center', va='top', fontfamily='monospace')
    
    fig.suptitle('Calcium-Cytokine Coupling Analysis', fontsize=12, fontweight='bold', y=1.02)
    plt.tight_layout()
    
    out_file = os.path.join(OUTPUT_DIR, 'Figure_Calcium_Cytokine.png')
    fig.savefig(out_file, dpi=300, bbox_inches='tight')
    fig.savefig(out_file.replace('.png', '.pdf'), bbox_inches='tight')
    plt.close()
    print(f"  Saved: {out_file}")

# =============================================================================
# FIGURE 5: COMPREHENSIVE GRID
# =============================================================================

def create_comprehensive_grid():
    setup_style()
    
    cells = get_all_cells()
    if not cells:
        print("  No data found!")
        return
    
    params = [('Ca_dend', 'Ca²⁺'), ('voltage', 'Voltage'), ('IL1b_soma', 'IL-1β'), 
              ('IL6_soma', 'IL-6'), ('TNFa_soma', 'TNF-α')]
    
    fig, axes = plt.subplots(len(cells), len(params), figsize=(14, 10))
    
    for i, cell in enumerate(cells):
        color = COLORS[cell['group']]
        data = cell['data']
        time_pct = np.linspace(0, 100, len(data))
        
        for j, (col_key, param_name) in enumerate(params):
            ax = axes[i, j]
            values = data[:, COLUMNS[col_key]]
            
            ax.plot(time_pct, values, color=color, linewidth=0.8)
            ax.fill_between(time_pct, np.min(values), values, color=color, alpha=0.2)
            
            peak_idx = np.argmax(values)
            ax.scatter(time_pct[peak_idx], values[peak_idx], s=20, c=color, edgecolors='black', linewidths=0.3, zorder=5)
            ax.text(0.95, 0.95, f'{values[peak_idx]:.2e}', transform=ax.transAxes, fontsize=5, ha='right', va='top', color='gray')
            
            if j == 0:
                g_label = 'P' if cell['group'] == 'pathological' else 'H'
                ax.set_ylabel(f"{cell['name']} ({g_label})\n{cell['real_time']:.0f}s", fontsize=6, fontweight='bold')
            if i == 0:
                ax.set_title(param_name, fontsize=8, fontweight='bold')
            if i == len(cells) - 1:
                ax.set_xlabel('Time (%)', fontsize=6)
            else:
                ax.set_xticklabels([])
            
            ax.ticklabel_format(style='scientific', axis='y', scilimits=(0,0))
    
    fig.suptitle('Comprehensive Results: All Cells × All Parameters', fontsize=11, fontweight='bold', y=1.01)
    
    legend_elements = [Patch(facecolor=COLORS['pathological'], label='Pathological'),
                       Patch(facecolor=COLORS['physiological'], label='Physiological')]
    fig.legend(handles=legend_elements, loc='upper right', bbox_to_anchor=(0.99, 0.99), frameon=False)
    
    plt.tight_layout()
    
    out_file = os.path.join(OUTPUT_DIR, 'Figure_Results_Comprehensive.png')
    fig.savefig(out_file, dpi=300, bbox_inches='tight')
    fig.savefig(out_file.replace('.png', '.pdf'), bbox_inches='tight')
    plt.close()
    print(f"  Saved: {out_file}")

# =============================================================================
# SUMMARY
# =============================================================================

def print_summary():
    cells = get_all_cells()
    
    print("\n" + "="*90)
    print("RESULTS FILE SUMMARY")
    print("="*90)
    
    print(f"\n{'Cell':<12} {'Group':<8} {'Time(s)':<10} {'Ca Peak':<12} {'V Change':<10} {'IL1b Peak':<12}")
    print("-"*90)
    
    for cell in cells:
        data = cell['data']
        ca_peak = np.max(data[:, COLUMNS['Ca_dend']])
        v_change = np.max(data[:, COLUMNS['voltage']]) - data[0, COLUMNS['voltage']]
        il1b_peak = np.max(data[:, COLUMNS['IL1b_soma']])
        
        print(f"{cell['name']:<12} {cell['group'][:4]:<8} {cell['real_time']:<10.1f} "
              f"{ca_peak:<12.2e} {v_change:<10.2f} {il1b_peak:<12.2e}")
    
    print("="*90)
    
    if cells:
        path_times = [c['real_time'] for c in cells if c['group'] == 'pathological']
        phys_times = [c['real_time'] for c in cells if c['group'] == 'physiological']
        
        if path_times and phys_times:
            print(f"\nPhysiological {np.mean(phys_times)/np.mean(path_times):.0f}x slower than Pathological")
    print("="*90)

# =============================================================================
# RUN
# =============================================================================

if __name__ == "__main__":
    print("="*60)
    print("COMPREHENSIVE RESULTS ANALYSIS")
    print("="*60)
    
    print("\n[1] Soma vs Dendrite...")
    create_soma_dendrite_figure()
    
    print("\n[2] Ionic dynamics...")
    create_ionic_figure()
    
    print("\n[3] Voltage dynamics...")
    create_voltage_figure()
    
    print("\n[4] Calcium-Cytokine coupling...")
    create_calcium_cytokine_figure()
    
    print("\n[5] Comprehensive grid...")
    create_comprehensive_grid()
    
    print_summary()
    
    print("\nDONE!")