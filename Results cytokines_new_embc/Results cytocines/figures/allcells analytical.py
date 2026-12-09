#!/usr/bin/env python3
"""
===============================================================================
COMPREHENSIVE FIGURE: ALL CELLS × ALL PARAMETERS
===============================================================================
Explicit paths για κάθε αρχείο
"""

import numpy as np
import matplotlib.pyplot as plt
import os
import re

# =============================================================================
# DATA CONFIGURATION - EXACT PATHS
# =============================================================================

OUTPUT_DIR = 'C:/Users/tsimp/msglia1-main/Results cytocines/figures'

DATA_CONFIG = {
    'pathological': [
        # Cell P1: m23_tsirka
        {
            'name': 'm23',
            'IL1b': 'C:/Users/tsimp/msglia1-main/Results cytocines/m23_tsirka/2500ms/IL1b_dynamics real time 300.09 s.txt',
            'IL6': 'C:/Users/tsimp/msglia1-main/Results cytocines/m23_tsirka/2500ms/IL6_dynamics real 62.18s.txt',
            'TNFa': 'C:/Users/tsimp/msglia1-main/Results cytocines/m23_tsirka/2500ms/TNFa_dynamics real time 73.14.txt',
        },
        # Cell P2: m30_tsirka
        {
            'name': 'm30',
            'IL1b': 'C:/Users/tsimp/msglia1-main/Results cytocines/m30_tsirka/2500ms/IL1b_dynamics_real 136.54s.txt',
            'IL6': 'C:/Users/tsimp/msglia1-main/Results cytocines/m30_tsirka/2500ms/IL6_dynamics real 26.36s.txt',
            'TNFa': 'C:/Users/tsimp/msglia1-main/Results cytocines/m30_tsirka/2500ms/TNFa_dynamics real 34.62s.txt',
        },
        # Cell P3: m32_tsirka
        {
            'name': 'm32',
            'IL1b': 'C:/Users/tsimp/msglia1-main/Results cytocines/m32_tsirka/2500ms/IL1b_dynamics 203.84s.txt',
            'IL6': 'C:/Users/tsimp/msglia1-main/Results cytocines/m32_tsirka/2500ms/IL6_dynamics 32.51s.txt',
            'TNFa': 'C:/Users/tsimp/msglia1-main/Results cytocines/m32_tsirka/2500ms/TNFa_dynamics real 45.92s.txt',
        },
    ],
    'physiological': [
        # Cell N1: ohgomori 15
        {
            'name': 'ohg15',
            'IL1b': 'C:/Users/tsimp/msglia1-main/Results cytocines/ohgomori 15/2500ms/IL1b_dynamics 2685.8s.txt',
            'IL6': 'C:/Users/tsimp/msglia1-main/Results cytocines/ohgomori 15/2500ms/IL6_dynamics 448.47s.txt',
            'TNFa': 'C:/Users/tsimp/msglia1-main/Results cytocines/ohgomori 15/2500ms/TNFa_dynamics 290.98s.txt',
        },
        # Cell N2: ohgomori 100.1
        {
            'name': 'ohg100.1',
            'IL1b': 'C:/Users/tsimp/msglia1-main/Results cytocines/ohgomori 100.1/2500ms/IL1b_dynamics real 3008.4s.txt',
            'IL6': 'C:/Users/tsimp/msglia1-main/Results cytocines/ohgomori 100.1/2500ms/IL6_dynamics 565.93s.txt',
            'TNFa': 'C:/Users/tsimp/msglia1-main/Results cytocines/ohgomori 100.1/2500ms/TNFa_dynamics real 685.33s.txt',
        },
        # Cell N3: ohgomori 100.6
        {
            'name': 'ohg100.6',
            'IL1b': 'C:/Users/tsimp/msglia1-main/Results cytocines/ohgomori 100.6/2500ms/IL1b_dynamics 2780.5s.txt',
            'IL6': 'C:/Users/tsimp/msglia1-main/Results cytocines/ohgomori 100.6/2500ms/IL6_dynamics 933.6s.txt',
            'TNFa': 'C:/Users/tsimp/msglia1-main/Results cytocines/ohgomori 100.6/2500ms/TNFa_dynamics 520.38s.txt',
        },
    ],
}

# Parameters: (display_name, file_key, column_index)
# IL1b file columns: 0=Time, 1=LPS, 2=Pro-IL1b, 3=IL-1β, 4=Inflammasome, 5=IL-10, 6=TGF-β, 7=TNF-α
# IL6 file columns: 0=Time, 1=LPS, 2=IL-6, 3=IL-10, 4=STAT3
# TNFa file columns: 0=Time, 1=LPS, 2=TNF-α, 3=IL-10, 4=TGF-β, 5=NF-κB

PARAMETERS = [
    ('IL-1β', 'IL1b', 3),
    ('IL-6', 'IL6', 2),
    ('TNF-α', 'TNFa', 2),
    ('NF-κB', 'TNFa', 5),
    ('STAT3', 'IL6', 4),
    ('Inflammasome', 'IL1b', 4),
    ('IL-10 (from IL1b)', 'IL1b', 5),
    ('TGF-β', 'IL1b', 6),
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
        'font.size': 6,
        'axes.titlesize': 7,
        'axes.labelsize': 6,
        'xtick.labelsize': 5,
        'ytick.labelsize': 5,
        'axes.linewidth': 0.4,
        'lines.linewidth': 0.8,
        'figure.dpi': 300,
        'savefig.dpi': 300,
        'axes.spines.top': False,
        'axes.spines.right': False,
    })

def load_data(filepath):
    """Load dynamics file."""
    try:
        return np.loadtxt(filepath)
    except Exception as e:
        print(f"  Error loading {filepath}: {e}")
        return None

def get_real_time(filepath):
    """Extract real time from filename."""
    match = re.search(r'(\d+\.?\d*)\s*s', os.path.basename(filepath))
    return float(match.group(1)) if match else None

def get_all_cells():
    """Get flat list of all cells with their info."""
    cells = []
    for group in ['pathological', 'physiological']:
        for cell in DATA_CONFIG[group]:
            cells.append({
                'name': cell['name'],
                'group': group,
                'files': {k: v for k, v in cell.items() if k != 'name'}
            })
    return cells

# =============================================================================
# MAIN COMPREHENSIVE FIGURE
# =============================================================================

def create_comprehensive_figure():
    setup_style()
    os.makedirs(OUTPUT_DIR, exist_ok=True)
    
    cells = get_all_cells()
    n_cells = len(cells)
    n_params = len(PARAMETERS)
    
    fig, axes = plt.subplots(n_cells, n_params, figsize=(16, 9))
    
    print(f"Creating {n_cells} x {n_params} grid...")
    
    # First pass: collect data and find ranges per parameter
    all_data = {}
    param_ranges = {p[0]: {'min': np.inf, 'max': -np.inf} for p in PARAMETERS}
    
    for cell in cells:
        cell_name = cell['name']
        all_data[cell_name] = {}
        
        for param_name, file_key, col_idx in PARAMETERS:
            if file_key in cell['files']:
                filepath = cell['files'][file_key]
                data = load_data(filepath)
                
                if data is not None and col_idx < data.shape[1]:
                    all_data[cell_name][param_name] = {
                        'time': data[:, 0],
                        'values': data[:, col_idx],
                        'real_time': get_real_time(filepath),
                    }
                    
                    vmin, vmax = np.min(data[:, col_idx]), np.max(data[:, col_idx])
                    param_ranges[param_name]['min'] = min(param_ranges[param_name]['min'], vmin)
                    param_ranges[param_name]['max'] = max(param_ranges[param_name]['max'], vmax)
    
    # Second pass: plot
    for i, cell in enumerate(cells):
        cell_name = cell['name']
        group = cell['group']
        color = COLORS[group]
        
        for j, (param_name, _, _) in enumerate(PARAMETERS):
            ax = axes[i, j]
            
            if cell_name in all_data and param_name in all_data[cell_name]:
                d = all_data[cell_name][param_name]
                
                # Normalize time to 0-100%
                time_pct = 100 * (d['time'] - d['time'][0]) / (d['time'][-1] - d['time'][0])
                
                ax.plot(time_pct, d['values'], color=color, linewidth=0.8)
                ax.fill_between(time_pct, 0, d['values'], color=color, alpha=0.2)
                
                # Peak marker
                peak_idx = np.argmax(d['values'])
                ax.scatter(time_pct[peak_idx], d['values'][peak_idx], 
                          color=color, s=12, zorder=5, edgecolors='white', linewidths=0.3)
                
                # Peak value + real time
                info = f'{d["values"][peak_idx]:.2e}'
                if d['real_time']:
                    info += f'\n({d["real_time"]:.0f}s)'
                ax.text(0.95, 0.95, info, transform=ax.transAxes,
                       fontsize=4, ha='right', va='top', color='gray')
            else:
                ax.text(0.5, 0.5, 'No data', transform=ax.transAxes,
                       ha='center', va='center', fontsize=6, color='gray')
            
            ax.ticklabel_format(style='scientific', axis='y', scilimits=(0,0))
            
            # Row labels
            if j == 0:
                g_label = 'P' if group == 'pathological' else 'H'
                ax.set_ylabel(f'{cell_name} ({g_label})', fontsize=6, fontweight='bold')
            
            # Column labels
            if i == 0:
                ax.set_title(param_name, fontsize=7, fontweight='bold')
            
            # X-axis
            if i == n_cells - 1:
                ax.set_xlabel('Time (%)', fontsize=5)
            else:
                ax.set_xticklabels([])
            
            # Consistent y-range per parameter
            if param_ranges[param_name]['max'] > param_ranges[param_name]['min']:
                margin = (param_ranges[param_name]['max'] - param_ranges[param_name]['min']) * 0.1
                ax.set_ylim(param_ranges[param_name]['min'] - margin, 
                           param_ranges[param_name]['max'] + margin)
            
            ax.set_xlim(0, 100)
    
    fig.suptitle('All Cells × All Parameters (2500ms LPS)', fontsize=10, fontweight='bold', y=1.01)
    
    from matplotlib.patches import Patch
    fig.legend(handles=[Patch(facecolor=COLORS['pathological'], label='Pathological (n=3)'),
                        Patch(facecolor=COLORS['physiological'], label='Physiological (n=3)')],
              loc='upper right', bbox_to_anchor=(0.99, 0.99), frameon=False, fontsize=6)
    
    plt.tight_layout()
    
    out_base = os.path.join(OUTPUT_DIR, 'Figure_Comprehensive_AllCells')
    fig.savefig(f'{out_base}.pdf', bbox_inches='tight')
    fig.savefig(f'{out_base}.png', dpi=300, bbox_inches='tight')
    plt.close()
    
    print(f"  Saved: {out_base}.pdf/png")

# =============================================================================
# PER-CELL FIGURES
# =============================================================================

def create_per_cell_figures():
    setup_style()
    
    cells = get_all_cells()
    
    for cell in cells:
        cell_name = cell['name']
        group = cell['group']
        color = COLORS[group]
        
        fig, axes = plt.subplots(2, 4, figsize=(14, 6))
        axes = axes.flatten()
        
        fig.suptitle(f'{cell_name} ({group.capitalize()}) - 2500ms LPS', fontsize=11, fontweight='bold')
        
        for j, (param_name, file_key, col_idx) in enumerate(PARAMETERS):
            ax = axes[j]
            
            if file_key in cell['files']:
                filepath = cell['files'][file_key]
                data = load_data(filepath)
                
                if data is not None and col_idx < data.shape[1]:
                    real_time = get_real_time(filepath)
                    
                    # Use real time for x-axis
                    if real_time:
                        time_sec = data[:, 0] * real_time / data[-1, 0]
                        xlabel = 'Time (s)'
                    else:
                        time_sec = data[:, 0]
                        xlabel = 'Time (ms)'
                    
                    values = data[:, col_idx]
                    
                    ax.plot(time_sec, values, color=color, linewidth=1.2)
                    ax.fill_between(time_sec, 0, values, color=color, alpha=0.2)
                    
                    # Peak
                    peak_idx = np.argmax(values)
                    ax.scatter(time_sec[peak_idx], values[peak_idx], color=color, s=40, zorder=5)
                    ax.annotate(f'Peak: {values[peak_idx]:.2e}\n@ {time_sec[peak_idx]:.1f}s',
                               xy=(time_sec[peak_idx], values[peak_idx]), fontsize=6,
                               xytext=(5, 5), textcoords='offset points',
                               bbox=dict(boxstyle='round', facecolor='white', alpha=0.8))
                    
                    ax.set_xlabel(xlabel)
                else:
                    ax.text(0.5, 0.5, 'Column error', transform=ax.transAxes, ha='center', color='gray')
            else:
                ax.text(0.5, 0.5, 'No file', transform=ax.transAxes, ha='center', color='gray')
            
            ax.set_title(param_name, fontsize=9, fontweight='bold')
            ax.set_ylabel('Concentration')
            ax.ticklabel_format(style='scientific', axis='y', scilimits=(0,0))
        
        plt.tight_layout()
        
        out_file = os.path.join(OUTPUT_DIR, f'Figure_Cell_{cell_name}.png')
        fig.savefig(out_file, dpi=300, bbox_inches='tight')
        plt.close()
        
        print(f"  Saved: Figure_Cell_{cell_name}.png")

# =============================================================================
# PER-PARAMETER FIGURES
# =============================================================================

def create_per_parameter_figures():
    setup_style()
    
    cells = get_all_cells()
    
    for param_name, file_key, col_idx in PARAMETERS:
        fig, axes = plt.subplots(2, 3, figsize=(12, 7))
        axes = axes.flatten()
        
        fig.suptitle(f'{param_name} - All Cells (2500ms LPS)', fontsize=11, fontweight='bold')
        
        for i, cell in enumerate(cells):
            ax = axes[i]
            cell_name = cell['name']
            group = cell['group']
            color = COLORS[group]
            
            if file_key in cell['files']:
                filepath = cell['files'][file_key]
                data = load_data(filepath)
                
                if data is not None and col_idx < data.shape[1]:
                    # Normalized time
                    time_pct = 100 * (data[:, 0] - data[0, 0]) / (data[-1, 0] - data[0, 0])
                    values = data[:, col_idx]
                    real_time = get_real_time(filepath)
                    
                    ax.plot(time_pct, values, color=color, linewidth=1.2)
                    ax.fill_between(time_pct, 0, values, color=color, alpha=0.25)
                    
                    # Peak
                    peak_idx = np.argmax(values)
                    ax.scatter(time_pct[peak_idx], values[peak_idx], color=color, s=50, zorder=5)
                    
                    info = f'Peak: {values[peak_idx]:.2e}'
                    if real_time:
                        info += f'\nTime: {real_time:.0f}s'
                    ax.text(0.95, 0.95, info, transform=ax.transAxes, fontsize=7,
                           ha='right', va='top', bbox=dict(facecolor='white', alpha=0.8))
                else:
                    ax.text(0.5, 0.5, 'Column error', transform=ax.transAxes, ha='center', color='gray')
            else:
                ax.text(0.5, 0.5, 'No file', transform=ax.transAxes, ha='center', color='gray')
            
            g_short = 'Path' if group == 'pathological' else 'Phys'
            ax.set_title(f'{cell_name} ({g_short})', fontsize=9, fontweight='bold', color=color)
            ax.set_xlabel('Time (%)')
            ax.set_ylabel(param_name)
            ax.ticklabel_format(style='scientific', axis='y', scilimits=(0,0))
            ax.set_xlim(0, 100)
        
        plt.tight_layout()
        
        # Clean filename
        param_clean = param_name.replace('-', '').replace('β', 'b').replace('α', 'a').replace('κ', 'k')
        param_clean = param_clean.replace(' ', '_').replace('(', '').replace(')', '')
        
        out_file = os.path.join(OUTPUT_DIR, f'Figure_Param_{param_clean}.png')
        fig.savefig(out_file, dpi=300, bbox_inches='tight')
        plt.close()
        
        print(f"  Saved: Figure_Param_{param_clean}.png")

# =============================================================================
# SUMMARY TABLE
# =============================================================================

def print_summary():
    print("\n" + "="*100)
    print("PEAK VALUES SUMMARY")
    print("="*100)
    
    cells = get_all_cells()
    
    # Header
    header = f"{'Cell':<10} {'Group':<6}"
    for param_name, _, _ in PARAMETERS:
        short = param_name[:8]
        header += f" {short:<12}"
    print(header)
    print("-"*100)
    
    # Data
    for cell in cells:
        row = f"{cell['name']:<10} {cell['group'][:4]:<6}"
        
        for param_name, file_key, col_idx in PARAMETERS:
            if file_key in cell['files']:
                data = load_data(cell['files'][file_key])
                if data is not None and col_idx < data.shape[1]:
                    peak = np.max(data[:, col_idx])
                    row += f" {peak:<12.2e}"
                else:
                    row += f" {'N/A':<12}"
            else:
                row += f" {'N/A':<12}"
        
        print(row)
    
    print("="*100)

# =============================================================================
# RUN
# =============================================================================

if __name__ == "__main__":
    print("="*60)
    print("COMPREHENSIVE ANALYSIS - EXPLICIT PATHS")
    print("="*60)
    
    print("\n[1] Main grid figure (6 cells × 8 params)...")
    create_comprehensive_figure()
    
    print("\n[2] Per-cell figures (6 figures)...")
    create_per_cell_figures()
    
    print("\n[3] Per-parameter figures (8 figures)...")
    create_per_parameter_figures()
    
    print_summary()
    
    print("\nDONE! All figures saved to:")
    print(f"  {OUTPUT_DIR}")