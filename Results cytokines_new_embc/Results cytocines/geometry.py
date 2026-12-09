# -*- coding: utf-8 -*-
"""
Created on Sat Dec 27 21:16:48 2025

@author: tsimp
"""

#!/usr/bin/env python3
"""
===============================================================================
VOLUME FRACTION ANALYSIS: ALL CELLS
===============================================================================
Plots geometry parameters from VolumFraction.txt:
- L (Distance from soma)
- V_Ratio (Volume ratio)
- Volume
- Surface
- Surface/Volume ratio
===============================================================================
"""

import numpy as np
import matplotlib.pyplot as plt
import os

# =============================================================================
# DATA CONFIGURATION - EXACT PATHS
# =============================================================================

OUTPUT_DIR = 'C:/Users/tsimp/msglia1-main/Results cytocines/figures'

DATA_CONFIG = {
    'pathological': [
        {
            'name': 'm23',
            'VolumFraction': 'C:/Users/tsimp/msglia1-main/Results cytocines/m23_tsirka/VolumFraction.txt',
        },
        {
            'name': 'm30',
            'VolumFraction': 'C:/Users/tsimp/msglia1-main/Results cytocines/m30_tsirka/VolumFraction.txt',
        },
        {
            'name': 'm32',
            'VolumFraction': 'C:/Users/tsimp/msglia1-main/Results cytocines/m32_tsirka/VolumFraction.txt',
        },
    ],
    'physiological': [
        {
            'name': 'ohg15',
            'VolumFraction': 'C:/Users/tsimp/msglia1-main/Results cytocines/ohgomori 15/VolumFraction.txt',
        },
        {
            'name': 'ohg100.1',
            'VolumFraction': 'C:/Users/tsimp/msglia1-main/Results cytocines/ohgomori 100.1/VolumFraction.txt',
        },
        {
            'name': 'ohg100.6',
            'VolumFraction': 'C:/Users/tsimp/msglia1-main/Results cytocines/ohgomori 100.6/VolumFraction.txt',
        },
    ],
}

# Column definitions for VolumFraction.txt
# Columns: L, V_Ratio, Volume, Surface, S/V
GEOMETRY_PARAMS = [
    ('Distance (L)', 0, 'μm'),
    ('V_Ratio', 1, ''),
    ('Volume', 2, 'μm³'),
    ('Surface', 3, 'μm²'),
    ('S/V Ratio', 4, 'μm⁻¹'),
]

COLORS = {
    'pathological': '#E64B35',
    'physiological': '#4DBBD5',
}

# =============================================================================
# FUNCTIONS
# =============================================================================

def setup_style():
    plt.rcParams.update({
        'font.family': 'sans-serif',
        'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'],
        'font.size': 7,
        'axes.titlesize': 9,
        'axes.labelsize': 8,
        'xtick.labelsize': 7,
        'ytick.labelsize': 7,
        'axes.linewidth': 0.5,
        'lines.linewidth': 1.0,
        'figure.dpi': 300,
        'savefig.dpi': 300,
        'axes.spines.top': False,
        'axes.spines.right': False,
    })

def load_volume_fraction(filepath):
    """Load VolumFraction.txt with multi-block support."""
    if not os.path.exists(filepath):
        print(f"  File not found: {filepath}")
        return None
    
    rows = []
    with open(filepath, 'r') as f:
        for line in f:
            line = line.strip()
            # Skip header lines
            if not line or line.startswith('L'):
                continue
            try:
                vals = [float(x) for x in line.split()]
                if len(vals) >= 5:
                    rows.append(vals[:5])
            except:
                continue
    
    if rows:
        return np.array(rows)
    return None

def get_all_cells():
    """Get flat list of all cells."""
    cells = []
    for group in ['pathological', 'physiological']:
        for cell in DATA_CONFIG[group]:
            cells.append({
                'name': cell['name'],
                'group': group,
                'filepath': cell['VolumFraction']
            })
    return cells

def mark_important(ax, x, y, color='black', size=100):
    """Add unfilled circle marker."""
    ax.scatter(x, y, s=size, facecolors='none', edgecolors=color, linewidths=1.5, zorder=10)

# =============================================================================
# FIGURE 1: ALL CELLS GRID (Cells × Parameters)
# =============================================================================

def create_grid_figure():
    """6 cells × 5 parameters grid."""
    setup_style()
    os.makedirs(OUTPUT_DIR, exist_ok=True)
    
    cells = get_all_cells()
    n_cells = len(cells)
    n_params = len(GEOMETRY_PARAMS)
    
    fig, axes = plt.subplots(n_cells, n_params, figsize=(14, 10))
    
    print(f"Creating {n_cells} x {n_params} grid...")
    
    # Collect data and ranges
    all_data = {}
    param_ranges = {p[0]: {'min': np.inf, 'max': -np.inf} for p in GEOMETRY_PARAMS}
    
    for cell in cells:
        data = load_volume_fraction(cell['filepath'])
        if data is not None:
            all_data[cell['name']] = data
            for param_name, col_idx, _ in GEOMETRY_PARAMS:
                param_ranges[param_name]['min'] = min(param_ranges[param_name]['min'], np.min(data[:, col_idx]))
                param_ranges[param_name]['max'] = max(param_ranges[param_name]['max'], np.max(data[:, col_idx]))
    
    # Plot
    for i, cell in enumerate(cells):
        color = COLORS[cell['group']]
        
        for j, (param_name, col_idx, unit) in enumerate(GEOMETRY_PARAMS):
            ax = axes[i, j]
            
            if cell['name'] in all_data:
                data = all_data[cell['name']]
                
                # X-axis: row index (segment number)
                x = np.arange(len(data))
                y = data[:, col_idx]
                
                ax.plot(x, y, color=color, linewidth=0.8)
                ax.fill_between(x, 0, y, color=color, alpha=0.2)
                
                # Mark max value with unfilled circle
                max_idx = np.argmax(y)
                ax.scatter(x[max_idx], y[max_idx], color=color, s=20, zorder=5)
                mark_important(ax, x[max_idx], y[max_idx], color='black', size=60)
                
                # Stats text
                ax.text(0.95, 0.95, f'Max: {np.max(y):.2f}\nSum: {np.sum(y):.1f}',
                       transform=ax.transAxes, fontsize=5, ha='right', va='top', color='gray')
            else:
                ax.text(0.5, 0.5, 'No data', transform=ax.transAxes, ha='center', color='gray')
            
            # Labels
            if j == 0:
                g_label = 'P' if cell['group'] == 'pathological' else 'H'
                ax.set_ylabel(f"{cell['name']} ({g_label})", fontsize=7, fontweight='bold')
            
            if i == 0:
                title = f'{param_name}'
                if unit:
                    title += f' ({unit})'
                ax.set_title(title, fontsize=8, fontweight='bold')
            
            if i == n_cells - 1:
                ax.set_xlabel('Segment #', fontsize=6)
            else:
                ax.set_xticklabels([])
    
    fig.suptitle('Volume Fraction Analysis: All Cells × All Parameters', fontsize=11, fontweight='bold', y=1.01)
    
    from matplotlib.patches import Patch
    from matplotlib.lines import Line2D
    legend_elements = [
        Patch(facecolor=COLORS['pathological'], alpha=0.7, label='Pathological'),
        Patch(facecolor=COLORS['physiological'], alpha=0.7, label='Physiological'),
        Line2D([0], [0], marker='o', color='w', markerfacecolor='none', 
               markeredgecolor='black', markersize=8, markeredgewidth=1.5, label='Max value'),
    ]
    fig.legend(handles=legend_elements, loc='upper right', bbox_to_anchor=(0.99, 0.99), frameon=False, fontsize=7)
    
    plt.tight_layout()
    
    out_base = os.path.join(OUTPUT_DIR, 'Figure_VolumeFraction_Grid')
    fig.savefig(f'{out_base}.pdf', bbox_inches='tight')
    fig.savefig(f'{out_base}.png', dpi=300, bbox_inches='tight')
    plt.close()
    
    print(f"  Saved: {out_base}.pdf/png")

# =============================================================================
# FIGURE 2: COMPARISON BAR CHARTS
# =============================================================================

def create_comparison_figure():
    """Bar charts comparing summary statistics."""
    setup_style()
    
    cells = get_all_cells()
    
    # Collect summary stats
    stats = {
        'Total Volume': [],
        'Total Surface': [],
        'Max S/V': [],
        'Mean S/V': [],
        'Max Distance': [],
        'N Segments': [],
    }
    cell_names = []
    cell_colors = []
    
    for cell in cells:
        data = load_volume_fraction(cell['filepath'])
        if data is not None:
            cell_names.append(cell['name'])
            cell_colors.append(COLORS[cell['group']])
            
            stats['Total Volume'].append(np.sum(data[:, 2]))
            stats['Total Surface'].append(np.sum(data[:, 3]))
            stats['Max S/V'].append(np.max(data[:, 4]))
            stats['Mean S/V'].append(np.mean(data[:, 4]))
            stats['Max Distance'].append(np.max(data[:, 0]))
            stats['N Segments'].append(len(data))
    
    n_stats = len(stats)
    fig, axes = plt.subplots(2, 3, figsize=(12, 8))
    axes = axes.flatten()
    
    for idx, (stat_name, values) in enumerate(stats.items()):
        ax = axes[idx]
        
        x = np.arange(len(cell_names))
        bars = ax.bar(x, values, color=cell_colors, edgecolor='black', linewidth=0.5, alpha=0.8)
        
        # Find max and mark with unfilled circle
        max_idx = np.argmax(values)
        mark_important(ax, x[max_idx], values[max_idx], color='black', size=100)
        
        # Add value labels
        for i, v in enumerate(values):
            ax.text(i, v + max(values)*0.02, f'{v:.1f}', ha='center', fontsize=6)
        
        ax.set_xticks(x)
        ax.set_xticklabels(cell_names, rotation=45, ha='right', fontsize=7)
        ax.set_ylabel(stat_name, fontsize=8)
        ax.set_title(stat_name, fontsize=9, fontweight='bold')
        
        # Add group means
        path_vals = [values[i] for i, c in enumerate(cells) if c['group'] == 'pathological']
        phys_vals = [values[i] for i, c in enumerate(cells) if c['group'] == 'physiological']
        
        if path_vals and phys_vals:
            path_mean = np.mean(path_vals)
            phys_mean = np.mean(phys_vals)
            ax.axhline(path_mean, color=COLORS['pathological'], linestyle='--', linewidth=1, alpha=0.7)
            ax.axhline(phys_mean, color=COLORS['physiological'], linestyle='--', linewidth=1, alpha=0.7)
    
    fig.suptitle('Geometry Summary Statistics', fontsize=11, fontweight='bold')
    
    from matplotlib.patches import Patch
    legend_elements = [
        Patch(facecolor=COLORS['pathological'], label='Pathological'),
        Patch(facecolor=COLORS['physiological'], label='Physiological'),
    ]
    fig.legend(handles=legend_elements, loc='upper right', bbox_to_anchor=(0.99, 0.98), frameon=False, fontsize=8)
    
    plt.tight_layout()
    
    out_file = os.path.join(OUTPUT_DIR, 'Figure_VolumeFraction_Summary.png')
    fig.savefig(out_file, dpi=300, bbox_inches='tight')
    plt.close()
    
    print(f"  Saved: {out_file}")

# =============================================================================
# FIGURE 3: OVERLAY COMPARISON
# =============================================================================

def create_overlay_figure():
    """Overlay all cells for each parameter."""
    setup_style()
    
    cells = get_all_cells()
    
    fig, axes = plt.subplots(2, 3, figsize=(14, 8))
    axes = axes.flatten()
    
    params_to_plot = [
        ('Distance (L)', 0, 'μm'),
        ('Volume', 2, 'μm³'),
        ('Surface', 3, 'μm²'),
        ('S/V Ratio', 4, 'μm⁻¹'),
        ('V_Ratio', 1, ''),
    ]
    
    for idx, (param_name, col_idx, unit) in enumerate(params_to_plot):
        ax = axes[idx]
        
        max_val = 0
        max_cell = None
        max_x = 0
        
        for cell in cells:
            data = load_volume_fraction(cell['filepath'])
            if data is not None:
                color = COLORS[cell['group']]
                alpha = 0.8 if cell['group'] == 'pathological' else 0.6
                
                # Normalize x to percentage
                x = np.linspace(0, 100, len(data))
                y = data[:, col_idx]
                
                ax.plot(x, y, color=color, linewidth=1.2, alpha=alpha, label=cell['name'])
                
                # Track max
                if np.max(y) > max_val:
                    max_val = np.max(y)
                    max_cell = cell['name']
                    max_x = x[np.argmax(y)]
        
        # Mark overall max
        if max_val > 0:
            mark_important(ax, max_x, max_val, color='black', size=100)
            ax.annotate(f'{max_cell}', xy=(max_x, max_val), fontsize=6,
                       xytext=(5, 5), textcoords='offset points')
        
        title = f'{param_name}'
        if unit:
            title += f' ({unit})'
        ax.set_title(title, fontsize=9, fontweight='bold')
        ax.set_xlabel('Normalized position (%)', fontsize=7)
        ax.set_ylabel(param_name, fontsize=7)
        ax.legend(fontsize=5, loc='best', frameon=False)
    
    # Empty last subplot - use for legend
    axes[-1].axis('off')
    from matplotlib.patches import Patch
    legend_elements = [
        Patch(facecolor=COLORS['pathological'], label='Pathological (m23, m30, m32)'),
        Patch(facecolor=COLORS['physiological'], label='Physiological (ohg15, ohg100.1, ohg100.6)'),
    ]
    axes[-1].legend(handles=legend_elements, loc='center', frameon=False, fontsize=10)
    
    fig.suptitle('Geometry Parameters: All Cells Overlay', fontsize=11, fontweight='bold')
    
    plt.tight_layout()
    
    out_file = os.path.join(OUTPUT_DIR, 'Figure_VolumeFraction_Overlay.png')
    fig.savefig(out_file, dpi=300, bbox_inches='tight')
    plt.close()
    
    print(f"  Saved: {out_file}")

# =============================================================================
# FIGURE 4: GROUP COMPARISON (Mean ± SEM)
# =============================================================================

def create_group_comparison_figure():
    """Compare pathological vs physiological with mean ± SEM."""
    setup_style()
    
    cells = get_all_cells()
    
    fig, axes = plt.subplots(2, 3, figsize=(14, 8))
    axes = axes.flatten()
    
    params_to_plot = [
        ('Distance (L)', 0, 'μm'),
        ('Volume', 2, 'μm³'),
        ('Surface', 3, 'μm²'),
        ('S/V Ratio', 4, 'μm⁻¹'),
        ('V_Ratio', 1, ''),
    ]
    
    for idx, (param_name, col_idx, unit) in enumerate(params_to_plot):
        ax = axes[idx]
        
        for group, color in [('pathological', COLORS['pathological']), 
                             ('physiological', COLORS['physiological'])]:
            
            group_data = []
            for cell in cells:
                if cell['group'] == group:
                    data = load_volume_fraction(cell['filepath'])
                    if data is not None:
                        group_data.append(data[:, col_idx])
            
            if group_data:
                # Interpolate to common length
                max_len = max(len(d) for d in group_data)
                interp_data = []
                for d in group_data:
                    x_old = np.linspace(0, 100, len(d))
                    x_new = np.linspace(0, 100, max_len)
                    interp_data.append(np.interp(x_new, x_old, d))
                
                interp_data = np.array(interp_data)
                mean = np.mean(interp_data, axis=0)
                sem = np.std(interp_data, axis=0) / np.sqrt(len(interp_data))
                
                x = np.linspace(0, 100, max_len)
                
                ax.plot(x, mean, color=color, linewidth=1.5, label=f'{group.capitalize()} (n={len(group_data)})')
                ax.fill_between(x, mean - sem, mean + sem, color=color, alpha=0.2)
                
                # Mark peak of mean
                peak_idx = np.argmax(mean)
                mark_important(ax, x[peak_idx], mean[peak_idx], color=color, size=80)
        
        title = f'{param_name}'
        if unit:
            title += f' ({unit})'
        ax.set_title(title, fontsize=9, fontweight='bold')
        ax.set_xlabel('Normalized position (%)', fontsize=7)
        ax.set_ylabel(param_name, fontsize=7)
        ax.legend(fontsize=6, loc='best', frameon=False)
    
    # Stats in last panel
    axes[-1].axis('off')
    
    # Print fold changes
    stats_text = "Summary Statistics:\n\n"
    for param_name, col_idx, unit in params_to_plot:
        path_vals = []
        phys_vals = []
        for cell in cells:
            data = load_volume_fraction(cell['filepath'])
            if data is not None:
                if cell['group'] == 'pathological':
                    path_vals.append(np.mean(data[:, col_idx]))
                else:
                    phys_vals.append(np.mean(data[:, col_idx]))
        
        if path_vals and phys_vals:
            fold = np.mean(path_vals) / np.mean(phys_vals) if np.mean(phys_vals) > 0 else 0
            stats_text += f"{param_name}: {fold:.2f}x (P/H)\n"
    
    axes[-1].text(0.1, 0.5, stats_text, transform=axes[-1].transAxes, fontsize=9,
                 verticalalignment='center', fontfamily='monospace')
    
    fig.suptitle('Geometry: Pathological vs Physiological (Mean ± SEM)', fontsize=11, fontweight='bold')
    
    plt.tight_layout()
    
    out_file = os.path.join(OUTPUT_DIR, 'Figure_VolumeFraction_GroupComparison.png')
    fig.savefig(out_file, dpi=300, bbox_inches='tight')
    plt.close()
    
    print(f"  Saved: {out_file}")

# =============================================================================
# FIGURE 5: PER-CELL DETAILED
# =============================================================================

def create_per_cell_figures():
    """One figure per cell with all geometry parameters."""
    setup_style()
    
    cells = get_all_cells()
    
    for cell in cells:
        data = load_volume_fraction(cell['filepath'])
        if data is None:
            continue
        
        color = COLORS[cell['group']]
        
        fig, axes = plt.subplots(2, 3, figsize=(12, 7))
        axes = axes.flatten()
        
        for idx, (param_name, col_idx, unit) in enumerate(GEOMETRY_PARAMS):
            ax = axes[idx]
            
            x = np.arange(len(data))
            y = data[:, col_idx]
            
            ax.plot(x, y, color=color, linewidth=1.2)
            ax.fill_between(x, 0, y, color=color, alpha=0.2)
            
            # Mark max
            max_idx = np.argmax(y)
            ax.scatter(x[max_idx], y[max_idx], color=color, s=50, zorder=5)
            mark_important(ax, x[max_idx], y[max_idx], color='black', size=100)
            
            # Stats
            stats_text = f'Max: {np.max(y):.2f}\nMin: {np.min(y):.2f}\nMean: {np.mean(y):.2f}\nSum: {np.sum(y):.1f}'
            ax.text(0.95, 0.95, stats_text, transform=ax.transAxes, fontsize=6,
                   ha='right', va='top', bbox=dict(facecolor='white', alpha=0.8))
            
            title = f'{param_name}'
            if unit:
                title += f' ({unit})'
            ax.set_title(title, fontsize=9, fontweight='bold')
            ax.set_xlabel('Segment #', fontsize=7)
            ax.set_ylabel(param_name, fontsize=7)
        
        # Empty last panel
        axes[-1].axis('off')
        
        g_label = 'Pathological' if cell['group'] == 'pathological' else 'Physiological'
        fig.suptitle(f"{cell['name']} ({g_label}) - Geometry Analysis", fontsize=11, fontweight='bold')
        
        plt.tight_layout()
        
        out_file = os.path.join(OUTPUT_DIR, f"Figure_Geometry_{cell['name']}.png")
        fig.savefig(out_file, dpi=300, bbox_inches='tight')
        plt.close()
        
        print(f"  Saved: Figure_Geometry_{cell['name']}.png")

# =============================================================================
# PRINT SUMMARY TABLE
# =============================================================================

def print_summary():
    print("\n" + "="*80)
    print("GEOMETRY SUMMARY TABLE")
    print("="*80)
    
    cells = get_all_cells()
    
    header = f"{'Cell':<12} {'Group':<6} {'Volume':<10} {'Surface':<10} {'Max S/V':<10} {'Max L':<10} {'N Seg':<8}"
    print(header)
    print("-"*80)
    
    for cell in cells:
        data = load_volume_fraction(cell['filepath'])
        if data is not None:
            row = f"{cell['name']:<12} {cell['group'][:4]:<6} "
            row += f"{np.sum(data[:, 2]):<10.1f} "
            row += f"{np.sum(data[:, 3]):<10.1f} "
            row += f"{np.max(data[:, 4]):<10.2f} "
            row += f"{np.max(data[:, 0]):<10.2f} "
            row += f"{len(data):<8}"
            print(row)
    
    print("="*80)

# =============================================================================
# RUN
# =============================================================================

if __name__ == "__main__":
    print("="*60)
    print("VOLUME FRACTION GEOMETRY ANALYSIS")
    print("="*60)
    
    print("\n[1] Grid figure (6 cells × 5 params)...")
    create_grid_figure()
    
    print("\n[2] Summary bar charts...")
    create_comparison_figure()
    
    print("\n[3] Overlay figure...")
    create_overlay_figure()
    
    print("\n[4] Group comparison (Mean ± SEM)...")
    create_group_comparison_figure()
    
    print("\n[5] Per-cell detailed figures...")
    create_per_cell_figures()
    
    print_summary()
    
    print("\nDONE!")
    print(f"All figures saved to: {OUTPUT_DIR}")