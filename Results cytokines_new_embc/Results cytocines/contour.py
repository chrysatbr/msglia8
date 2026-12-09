#!/usr/bin/env python3
"""
===============================================================================
COMPLETE FLOW CYTOMETRY FIGURE
===============================================================================
- All 6 cells (3 pathological + 3 physiological)
- All cytokine combinations: IL-1β vs TNF-α, IL-1β vs IL-6, IL-6 vs TNF-α
- Bar charts for IL-1β, IL-6, TNF-α
===============================================================================
"""

import numpy as np
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.patches import Patch
from scipy.ndimage import gaussian_filter
from scipy import stats
import os

# =============================================================================
# DATA CONFIGURATION
# =============================================================================

OUTPUT_DIR = 'C:/Users/tsimp/msglia1-main/Results cytocines/figures'

DATA_CONFIG = {
    'pathological': [
        {
            'name': 'm23',
            'IL1b': 'C:/Users/tsimp/msglia1-main/Results cytocines/m23_tsirka/2500ms/IL1b_dynamics real time 300.09 s.txt',
            'IL6': 'C:/Users/tsimp/msglia1-main/Results cytocines/m23_tsirka/2500ms/IL6_dynamics real 62.18s.txt',
            'TNFa': 'C:/Users/tsimp/msglia1-main/Results cytocines/m23_tsirka/2500ms/TNFa_dynamics real time 73.14.txt',
            'results': 'C:/Users/tsimp/msglia1-main/Results cytocines/m23_tsirka/results 2500 ms.txt',
            'VolumFraction': 'C:/Users/tsimp/msglia1-main/Results cytocines/m23_tsirka/VolumFraction.txt',
        },
        {
            'name': 'm30',
            'IL1b': 'C:/Users/tsimp/msglia1-main/Results cytocines/m30_tsirka/2500ms/IL1b_dynamics_real 136.54s.txt',
            'IL6': 'C:/Users/tsimp/msglia1-main/Results cytocines/m30_tsirka/2500ms/IL6_dynamics real 26.36s.txt',
            'TNFa': 'C:/Users/tsimp/msglia1-main/Results cytocines/m30_tsirka/2500ms/TNFa_dynamics real 34.62s.txt',
            'results': 'C:/Users/tsimp/msglia1-main/Results cytocines/m30_tsirka/results real 192.75s.txt',
            'VolumFraction': 'C:/Users/tsimp/msglia1-main/Results cytocines/m30_tsirka/VolumFraction.txt',
        },
        {
            'name': 'm32',
            'IL1b': 'C:/Users/tsimp/msglia1-main/Results cytocines/m32_tsirka/2500ms/IL1b_dynamics 203.84s.txt',
            'IL6': 'C:/Users/tsimp/msglia1-main/Results cytocines/m32_tsirka/2500ms/IL6_dynamics 32.51s.txt',
            'TNFa': 'C:/Users/tsimp/msglia1-main/Results cytocines/m32_tsirka/2500ms/TNFa_dynamics real 45.92s.txt',
            'results': 'C:/Users/tsimp/msglia1-main/Results cytocines/m32_tsirka/results 228.16.txt',
            'VolumFraction': 'C:/Users/tsimp/msglia1-main/Results cytocines/m32_tsirka/VolumFraction.txt',
        },
    ],
    'physiological': [
        {
            'name': 'ohg15',
            'IL1b': 'C:/Users/tsimp/msglia1-main/Results cytocines/ohgomori 15/2500ms/IL1b_dynamics 2685.8s.txt',
            'IL6': 'C:/Users/tsimp/msglia1-main/Results cytocines/ohgomori 15/2500ms/IL6_dynamics 448.47s.txt',
            'TNFa': 'C:/Users/tsimp/msglia1-main/Results cytocines/ohgomori 15/2500ms/TNFa_dynamics 290.98s.txt',
            'results': 'C:/Users/tsimp/msglia1-main/Results cytocines/ohgomori 15/results 3193s.txt',
            'VolumFraction': 'C:/Users/tsimp/msglia1-main/Results cytocines/ohgomori 15/VolumFraction.txt',
        },
        {
            'name': 'ohg100.1',
            'IL1b': 'C:/Users/tsimp/msglia1-main/Results cytocines/ohgomori 100.1/2500ms/IL1b_dynamics real 3008.4s.txt',
            'IL6': 'C:/Users/tsimp/msglia1-main/Results cytocines/ohgomori 100.1/2500ms/IL6_dynamics 565.93s.txt',
            'TNFa': 'C:/Users/tsimp/msglia1-main/Results cytocines/ohgomori 100.1/2500ms/TNFa_dynamics real 685.33s.txt',
            'results': 'C:/Users/tsimp/msglia1-main/Results cytocines/ohgomori 100.1/results_real 3984.5s.txt',
            'VolumFraction': 'C:/Users/tsimp/msglia1-main/Results cytocines/ohgomori 100.1/VolumFraction.txt',
        },
        {
            'name': 'ohg100.6',
            'IL1b': 'C:/Users/tsimp/msglia1-main/Results cytocines/ohgomori 100.6/2500ms/IL1b_dynamics 2780.5s.txt',
            'IL6': 'C:/Users/tsimp/msglia1-main/Results cytocines/ohgomori 100.6/2500ms/IL6_dynamics 933.6s.txt',
            'TNFa': 'C:/Users/tsimp/msglia1-main/Results cytocines/ohgomori 100.6/2500ms/TNFa_dynamics 520.38s.txt',
            'results': 'C:/Users/tsimp/msglia1-main/Results cytocines/ohgomori 100.6/results 5669.1s.txt',
            'VolumFraction': 'C:/Users/tsimp/msglia1-main/Results cytocines/ohgomori 100.6/VolumFraction.txt',
        },
    ],
}

COLORS = {'pathological': '#E64B35', 'physiological': '#4DBBD5'}

# =============================================================================
# HELPER FUNCTIONS
# =============================================================================

def load_dynamics(filepath):
    if not os.path.exists(filepath):
        return None
    try:
        return np.loadtxt(filepath)
    except:
        return None

def load_geometry(filepath):
    if not os.path.exists(filepath):
        return None
    rows = []
    with open(filepath, 'r') as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith('L'):
                continue
            try:
                vals = [float(x) for x in line.split()]
                if len(vals) >= 5:
                    rows.append(vals[:5])
            except:
                continue
    return np.array(rows) if rows else None

def get_all_cells():
    cells = []
    for group in ['pathological', 'physiological']:
        for cell in DATA_CONFIG[group]:
            cells.append({'group': group, **cell})
    return cells

def extract_all_data():
    """Extract all data for all cells."""
    cells = get_all_cells()
    all_data = []
    
    for cell in cells:
        d = {'name': cell['name'], 'group': cell['group']}
        
        # IL-1β
        il1b_data = load_dynamics(cell['IL1b'])
        if il1b_data is not None:
            d['il1b'] = il1b_data[:, 3]
            d['il1b_peak'] = np.max(il1b_data[:, 3])
            d['il1b_auc'] = np.trapz(il1b_data[:, 3])
        
        # IL-6
        il6_data = load_dynamics(cell['IL6'])
        if il6_data is not None:
            d['il6'] = il6_data[:, 2]
            d['il6_peak'] = np.max(il6_data[:, 2])
            d['il6_auc'] = np.trapz(il6_data[:, 2])
        
        # TNF-α
        tnfa_data = load_dynamics(cell['TNFa'])
        if tnfa_data is not None:
            d['tnfa'] = tnfa_data[:, 2]
            d['tnfa_peak'] = np.max(tnfa_data[:, 2])
            d['tnfa_auc'] = np.trapz(tnfa_data[:, 2])
        
        # Geometry
        geom = load_geometry(cell['VolumFraction'])
        if geom is not None:
            d['volume'] = np.sum(geom[:, 2])
            d['surface'] = np.sum(geom[:, 3])
            d['sv_ratio'] = np.mean(geom[:, 4])
        
        all_data.append(d)
    
    return all_data

def add_significance(ax, x1, x2, y, p_val, h=0.02):
    """Add significance bar."""
    if p_val < 0.001:
        sig = '***'
    elif p_val < 0.01:
        sig = '**'
    elif p_val < 0.05:
        sig = '*'
    else:
        return
    
    ax.plot([x1, x1, x2, x2], [y, y+h, y+h, y], 'k-', linewidth=1)
    ax.text((x1+x2)/2, y+h, sig, ha='center', va='bottom', fontsize=12, fontweight='bold')

def plot_contour_with_quadrants(ax, x_data, y_data, x_thresh, y_thresh, cmap='Blues', title=''):
    """Plot contour with quadrant lines and percentages."""
    
    # 2D histogram
    h, xedges, yedges = np.histogram2d(x_data, y_data, bins=40)
    h = gaussian_filter(h, sigma=1.5)
    
    X, Y = np.meshgrid(xedges[:-1], yedges[:-1])
    levels = np.linspace(0, h.max(), 10)
    
    # Contour plot
    ax.contour(X, Y, h.T, levels=levels, colors='black', linewidths=0.4)
    ax.contourf(X, Y, h.T, levels=levels, cmap=cmap, alpha=0.7)
    
    # Quadrant lines
    ax.axvline(x_thresh, color='black', linestyle='-', linewidth=1)
    ax.axhline(y_thresh, color='black', linestyle='-', linewidth=1)
    
    # Calculate percentages
    n = len(x_data)
    q1 = np.sum((x_data < x_thresh) & (y_data >= y_thresh)) / n * 100  # Upper left
    q2 = np.sum((x_data >= x_thresh) & (y_data >= y_thresh)) / n * 100  # Upper right
    q3 = np.sum((x_data < x_thresh) & (y_data < y_thresh)) / n * 100   # Lower left
    q4 = np.sum((x_data >= x_thresh) & (y_data < y_thresh)) / n * 100  # Lower right
    
    # Add percentages
    ax.text(0.05, 0.95, f'{q1:.1f}', transform=ax.transAxes, fontsize=8, fontweight='bold', va='top')
    ax.text(0.95, 0.95, f'{q2:.1f}', transform=ax.transAxes, fontsize=8, fontweight='bold', va='top', ha='right')
    ax.text(0.05, 0.05, f'{q3:.1f}', transform=ax.transAxes, fontsize=8, fontweight='bold', va='bottom')
    ax.text(0.95, 0.05, f'{q4:.1f}', transform=ax.transAxes, fontsize=8, fontweight='bold', va='bottom', ha='right')
    
    ax.set_title(title, fontsize=9, fontweight='bold')
    ax.ticklabel_format(style='scientific', axis='both', scilimits=(0,0))
    
    return q2  # Return upper-right percentage (double positive)

# =============================================================================
# FIGURE 1: ALL CELLS - IL-1β vs TNF-α
# =============================================================================

def create_all_cells_il1b_tnfa():
    """All 6 cells: IL-1β vs TNF-α with bar chart."""
    
    os.makedirs(OUTPUT_DIR, exist_ok=True)
    all_data = extract_all_data()
    
    fig = plt.figure(figsize=(16, 10), facecolor='white')
    gs = gridspec.GridSpec(2, 4, figure=fig, hspace=0.35, wspace=0.3,
                          width_ratios=[1, 1, 1, 1.3])
    
    # Calculate global thresholds
    all_il1b = np.concatenate([d['il1b'] for d in all_data if 'il1b' in d])
    all_tnfa = np.concatenate([d['tnfa'] for d in all_data if 'tnfa' in d])
    
    il1b_thresh = np.percentile(all_il1b, 50)
    tnfa_thresh = np.percentile(all_tnfa, 50)
    
    # Row 1: Physiological cells (3)
    phys_cells = [d for d in all_data if d['group'] == 'physiological']
    for i, d in enumerate(phys_cells):
        ax = fig.add_subplot(gs[0, i])
        
        if 'il1b' in d and 'tnfa' in d:
            il1b = d['il1b']
            tnfa = d['tnfa']
            min_len = min(len(il1b), len(tnfa))
            
            plot_contour_with_quadrants(ax, tnfa[:min_len], il1b[:min_len], 
                                       tnfa_thresh, il1b_thresh, 
                                       cmap='Blues', title=f"{d['name']} (Physiological)")
        
        ax.set_xlabel('TNF-α')
        if i == 0:
            ax.set_ylabel('IL-1β')
    
    # Row 2: Pathological cells (3)
    path_cells = [d for d in all_data if d['group'] == 'pathological']
    for i, d in enumerate(path_cells):
        ax = fig.add_subplot(gs[1, i])
        
        if 'il1b' in d and 'tnfa' in d:
            il1b = d['il1b']
            tnfa = d['tnfa']
            min_len = min(len(il1b), len(tnfa))
            
            plot_contour_with_quadrants(ax, tnfa[:min_len], il1b[:min_len],
                                       tnfa_thresh, il1b_thresh,
                                       cmap='Reds', title=f"{d['name']} (Pathological)")
        
        ax.set_xlabel('TNF-α')
        if i == 0:
            ax.set_ylabel('IL-1β')
    
    # Bar charts (right column)
    # IL-1β Peak
    ax = fig.add_subplot(gs[0, 3])
    
    phys_il1b = [d['il1b_peak'] for d in all_data if d['group'] == 'physiological' and 'il1b_peak' in d]
    path_il1b = [d['il1b_peak'] for d in all_data if d['group'] == 'pathological' and 'il1b_peak' in d]
    
    x = [0, 1]
    means = [np.mean(phys_il1b), np.mean(path_il1b)]
    sems = [np.std(phys_il1b)/np.sqrt(len(phys_il1b)), np.std(path_il1b)/np.sqrt(len(path_il1b))]
    
    bars = ax.bar(x, means, 0.6, yerr=sems, capsize=5,
                 color=[COLORS['physiological'], COLORS['pathological']], 
                 edgecolor='black', linewidth=1)
    
    # Individual points
    for i, vals in enumerate([phys_il1b, path_il1b]):
        np.random.seed(42)
        jitter = np.random.uniform(-0.1, 0.1, len(vals))
        ax.scatter(i + jitter, vals, c='black', s=40, zorder=5)
    
    # Stats
    if phys_il1b and path_il1b:
        _, p = stats.mannwhitneyu(phys_il1b, path_il1b)
        y_max = max(means) + max(sems) * 2
        add_significance(ax, 0, 1, y_max, p)
    
    ax.set_xticks(x)
    ax.set_xticklabels(['Phys', 'Path'])
    ax.set_ylabel('IL-1β Peak')
    ax.set_title('IL-1β Peak', fontsize=10, fontweight='bold')
    ax.ticklabel_format(style='scientific', axis='y', scilimits=(0,0))
    
    # TNF-α Peak
    ax = fig.add_subplot(gs[1, 3])
    
    phys_tnfa = [d['tnfa_peak'] for d in all_data if d['group'] == 'physiological' and 'tnfa_peak' in d]
    path_tnfa = [d['tnfa_peak'] for d in all_data if d['group'] == 'pathological' and 'tnfa_peak' in d]
    
    means = [np.mean(phys_tnfa), np.mean(path_tnfa)]
    sems = [np.std(phys_tnfa)/np.sqrt(len(phys_tnfa)), np.std(path_tnfa)/np.sqrt(len(path_tnfa))]
    
    bars = ax.bar(x, means, 0.6, yerr=sems, capsize=5,
                 color=[COLORS['physiological'], COLORS['pathological']],
                 edgecolor='black', linewidth=1)
    
    for i, vals in enumerate([phys_tnfa, path_tnfa]):
        np.random.seed(42)
        jitter = np.random.uniform(-0.1, 0.1, len(vals))
        ax.scatter(i + jitter, vals, c='black', s=40, zorder=5)
    
    if phys_tnfa and path_tnfa:
        _, p = stats.mannwhitneyu(phys_tnfa, path_tnfa)
        y_max = max(means) + max(sems) * 2
        add_significance(ax, 0, 1, y_max, p)
    
    ax.set_xticks(x)
    ax.set_xticklabels(['Phys', 'Path'])
    ax.set_ylabel('TNF-α Peak')
    ax.set_title('TNF-α Peak', fontsize=10, fontweight='bold')
    ax.ticklabel_format(style='scientific', axis='y', scilimits=(0,0))
    
    fig.suptitle('IL-1β vs TNF-α: All Cells', fontsize=14, fontweight='bold')
    
    plt.tight_layout()
    
    out_file = os.path.join(OUTPUT_DIR, 'Figure_AllCells_IL1b_TNFa.png')
    fig.savefig(out_file, dpi=300, bbox_inches='tight', facecolor='white')
    fig.savefig(out_file.replace('.png', '.pdf'), bbox_inches='tight')
    plt.close()
    print(f"  Saved: {out_file}")

# =============================================================================
# FIGURE 2: ALL CELLS - IL-1β vs IL-6
# =============================================================================

def create_all_cells_il1b_il6():
    """All 6 cells: IL-1β vs IL-6 with bar chart."""
    
    all_data = extract_all_data()
    
    fig = plt.figure(figsize=(16, 10), facecolor='white')
    gs = gridspec.GridSpec(2, 4, figure=fig, hspace=0.35, wspace=0.3,
                          width_ratios=[1, 1, 1, 1.3])
    
    # Calculate global thresholds
    all_il1b = np.concatenate([d['il1b'] for d in all_data if 'il1b' in d])
    all_il6 = np.concatenate([d['il6'] for d in all_data if 'il6' in d])
    
    il1b_thresh = np.percentile(all_il1b, 50)
    il6_thresh = np.percentile(all_il6, 50)
    
    # Row 1: Physiological cells
    phys_cells = [d for d in all_data if d['group'] == 'physiological']
    for i, d in enumerate(phys_cells):
        ax = fig.add_subplot(gs[0, i])
        
        if 'il1b' in d and 'il6' in d:
            il1b = d['il1b']
            il6 = d['il6']
            min_len = min(len(il1b), len(il6))
            
            plot_contour_with_quadrants(ax, il6[:min_len], il1b[:min_len],
                                       il6_thresh, il1b_thresh,
                                       cmap='Blues', title=f"{d['name']} (Physiological)")
        
        ax.set_xlabel('IL-6')
        if i == 0:
            ax.set_ylabel('IL-1β')
    
    # Row 2: Pathological cells
    path_cells = [d for d in all_data if d['group'] == 'pathological']
    for i, d in enumerate(path_cells):
        ax = fig.add_subplot(gs[1, i])
        
        if 'il1b' in d and 'il6' in d:
            il1b = d['il1b']
            il6 = d['il6']
            min_len = min(len(il1b), len(il6))
            
            plot_contour_with_quadrants(ax, il6[:min_len], il1b[:min_len],
                                       il6_thresh, il1b_thresh,
                                       cmap='Reds', title=f"{d['name']} (Pathological)")
        
        ax.set_xlabel('IL-6')
        if i == 0:
            ax.set_ylabel('IL-1β')
    
    # Bar charts
    ax = fig.add_subplot(gs[0, 3])
    
    phys_il1b = [d['il1b_peak'] for d in all_data if d['group'] == 'physiological' and 'il1b_peak' in d]
    path_il1b = [d['il1b_peak'] for d in all_data if d['group'] == 'pathological' and 'il1b_peak' in d]
    
    x = [0, 1]
    means = [np.mean(phys_il1b), np.mean(path_il1b)]
    sems = [np.std(phys_il1b)/np.sqrt(len(phys_il1b)), np.std(path_il1b)/np.sqrt(len(path_il1b))]
    
    bars = ax.bar(x, means, 0.6, yerr=sems, capsize=5,
                 color=[COLORS['physiological'], COLORS['pathological']],
                 edgecolor='black', linewidth=1)
    
    for i, vals in enumerate([phys_il1b, path_il1b]):
        np.random.seed(42)
        jitter = np.random.uniform(-0.1, 0.1, len(vals))
        ax.scatter(i + jitter, vals, c='black', s=40, zorder=5)
    
    if phys_il1b and path_il1b:
        _, p = stats.mannwhitneyu(phys_il1b, path_il1b)
        y_max = max(means) + max(sems) * 2
        add_significance(ax, 0, 1, y_max, p)
    
    ax.set_xticks(x)
    ax.set_xticklabels(['Phys', 'Path'])
    ax.set_ylabel('IL-1β Peak')
    ax.set_title('IL-1β Peak', fontsize=10, fontweight='bold')
    ax.ticklabel_format(style='scientific', axis='y', scilimits=(0,0))
    
    # IL-6 bar
    ax = fig.add_subplot(gs[1, 3])
    
    phys_il6 = [d['il6_peak'] for d in all_data if d['group'] == 'physiological' and 'il6_peak' in d]
    path_il6 = [d['il6_peak'] for d in all_data if d['group'] == 'pathological' and 'il6_peak' in d]
    
    means = [np.mean(phys_il6), np.mean(path_il6)]
    sems = [np.std(phys_il6)/np.sqrt(len(phys_il6)), np.std(path_il6)/np.sqrt(len(path_il6))]
    
    bars = ax.bar(x, means, 0.6, yerr=sems, capsize=5,
                 color=[COLORS['physiological'], COLORS['pathological']],
                 edgecolor='black', linewidth=1)
    
    for i, vals in enumerate([phys_il6, path_il6]):
        np.random.seed(42)
        jitter = np.random.uniform(-0.1, 0.1, len(vals))
        ax.scatter(i + jitter, vals, c='black', s=40, zorder=5)
    
    if phys_il6 and path_il6:
        _, p = stats.mannwhitneyu(phys_il6, path_il6)
        y_max = max(means) + max(sems) * 2
        add_significance(ax, 0, 1, y_max, p)
    
    ax.set_xticks(x)
    ax.set_xticklabels(['Phys', 'Path'])
    ax.set_ylabel('IL-6 Peak')
    ax.set_title('IL-6 Peak', fontsize=10, fontweight='bold')
    ax.ticklabel_format(style='scientific', axis='y', scilimits=(0,0))
    
    fig.suptitle('IL-1β vs IL-6: All Cells', fontsize=14, fontweight='bold')
    
    plt.tight_layout()
    
    out_file = os.path.join(OUTPUT_DIR, 'Figure_AllCells_IL1b_IL6.png')
    fig.savefig(out_file, dpi=300, bbox_inches='tight', facecolor='white')
    fig.savefig(out_file.replace('.png', '.pdf'), bbox_inches='tight')
    plt.close()
    print(f"  Saved: {out_file}")

# =============================================================================
# FIGURE 3: COMPLETE 8-PANEL (Like Reference)
# =============================================================================

def create_complete_figure():
    """Complete figure like reference: 8 panels (A-H)."""
    
    all_data = extract_all_data()
    
    fig = plt.figure(figsize=(14, 14), facecolor='white')
    
    # Layout: 4 rows, 3 columns
    # Each row: 2 contour plots + 1 bar chart
    gs = gridspec.GridSpec(4, 3, figure=fig, hspace=0.35, wspace=0.3,
                          width_ratios=[1, 1, 1.2])
    
    # Combine data by group
    phys_cells = [d for d in all_data if d['group'] == 'physiological']
    path_cells = [d for d in all_data if d['group'] == 'pathological']
    
    # Calculate global thresholds
    all_il1b = np.concatenate([d['il1b'] for d in all_data if 'il1b' in d])
    all_il6 = np.concatenate([d['il6'] for d in all_data if 'il6' in d])
    all_tnfa = np.concatenate([d['tnfa'] for d in all_data if 'tnfa' in d])
    
    il1b_thresh = np.percentile(all_il1b, 50)
    il6_thresh = np.percentile(all_il6, 50)
    tnfa_thresh = np.percentile(all_tnfa, 50)
    
    # ============ Row 1-2: IL-1β vs TNF-α ============
    
    # Panel A: Physiological (combined)
    ax = fig.add_subplot(gs[0:2, 0])
    
    phys_il1b = np.concatenate([d['il1b'][:min(len(d['il1b']), len(d['tnfa']))] 
                                for d in phys_cells if 'il1b' in d and 'tnfa' in d])
    phys_tnfa = np.concatenate([d['tnfa'][:min(len(d['il1b']), len(d['tnfa']))] 
                                for d in phys_cells if 'il1b' in d and 'tnfa' in d])
    
    q2_phys = plot_contour_with_quadrants(ax, phys_tnfa, phys_il1b, 
                                          tnfa_thresh, il1b_thresh,
                                          cmap='Blues', title='')
    ax.set_xlabel('TNF-α', fontsize=11)
    ax.set_ylabel('IL-1β', fontsize=11)
    ax.text(-0.15, 1.05, 'A', transform=ax.transAxes, fontsize=16, fontweight='bold')
    ax.text(0.5, 1.02, 'Physiological', transform=ax.transAxes, fontsize=11, 
           fontweight='bold', ha='center')
    
    # Panel B: Pathological (combined)
    ax = fig.add_subplot(gs[0:2, 1])
    
    path_il1b = np.concatenate([d['il1b'][:min(len(d['il1b']), len(d['tnfa']))] 
                                for d in path_cells if 'il1b' in d and 'tnfa' in d])
    path_tnfa = np.concatenate([d['tnfa'][:min(len(d['il1b']), len(d['tnfa']))] 
                                for d in path_cells if 'il1b' in d and 'tnfa' in d])
    
    q2_path = plot_contour_with_quadrants(ax, path_tnfa, path_il1b,
                                          tnfa_thresh, il1b_thresh,
                                          cmap='Reds', title='')
    ax.set_xlabel('TNF-α', fontsize=11)
    ax.set_ylabel('IL-1β', fontsize=11)
    ax.text(-0.15, 1.05, 'B', transform=ax.transAxes, fontsize=16, fontweight='bold')
    ax.text(0.5, 1.02, 'Pathological', transform=ax.transAxes, fontsize=11,
           fontweight='bold', ha='center')
    
    # Panel C: IL-1β bar chart
    ax = fig.add_subplot(gs[0, 2])
    
    phys_il1b_peaks = [d['il1b_peak'] for d in phys_cells if 'il1b_peak' in d]
    path_il1b_peaks = [d['il1b_peak'] for d in path_cells if 'il1b_peak' in d]
    
    x = [0, 1]
    means = [np.mean(phys_il1b_peaks), np.mean(path_il1b_peaks)]
    sems = [np.std(phys_il1b_peaks)/np.sqrt(len(phys_il1b_peaks)), 
            np.std(path_il1b_peaks)/np.sqrt(len(path_il1b_peaks))]
    
    bars = ax.bar(x, means, 0.6, yerr=sems, capsize=5,
                 color=[COLORS['physiological'], COLORS['pathological']],
                 edgecolor='black', linewidth=1)
    
    for i, vals in enumerate([phys_il1b_peaks, path_il1b_peaks]):
        np.random.seed(42)
        jitter = np.random.uniform(-0.1, 0.1, len(vals))
        ax.scatter(i + jitter, vals, c='black', s=40, zorder=5)
    
    _, p = stats.mannwhitneyu(phys_il1b_peaks, path_il1b_peaks)
    y_max = max(means) + max(sems) * 2
    add_significance(ax, 0, 1, y_max, p)
    
    ax.set_xticks(x)
    ax.set_xticklabels(['Phys', 'Path'])
    ax.set_ylabel('IL-1β Peak\n(microglia)', fontsize=10)
    ax.text(-0.2, 1.05, 'C', transform=ax.transAxes, fontsize=16, fontweight='bold')
    ax.ticklabel_format(style='scientific', axis='y', scilimits=(0,0))
    
    # Panel D: TNF-α bar chart
    ax = fig.add_subplot(gs[1, 2])
    
    phys_tnfa_peaks = [d['tnfa_peak'] for d in phys_cells if 'tnfa_peak' in d]
    path_tnfa_peaks = [d['tnfa_peak'] for d in path_cells if 'tnfa_peak' in d]
    
    means = [np.mean(phys_tnfa_peaks), np.mean(path_tnfa_peaks)]
    sems = [np.std(phys_tnfa_peaks)/np.sqrt(len(phys_tnfa_peaks)),
            np.std(path_tnfa_peaks)/np.sqrt(len(path_tnfa_peaks))]
    
    bars = ax.bar(x, means, 0.6, yerr=sems, capsize=5,
                 color=[COLORS['physiological'], COLORS['pathological']],
                 edgecolor='black', linewidth=1)
    
    for i, vals in enumerate([phys_tnfa_peaks, path_tnfa_peaks]):
        np.random.seed(42)
        jitter = np.random.uniform(-0.1, 0.1, len(vals))
        ax.scatter(i + jitter, vals, c='black', s=40, zorder=5)
    
    _, p = stats.mannwhitneyu(phys_tnfa_peaks, path_tnfa_peaks)
    y_max = max(means) + max(sems) * 2
    add_significance(ax, 0, 1, y_max, p)
    
    ax.set_xticks(x)
    ax.set_xticklabels(['Phys', 'Path'])
    ax.set_ylabel('TNF-α Peak\n(microglia)', fontsize=10)
    ax.text(-0.2, 1.05, 'D', transform=ax.transAxes, fontsize=16, fontweight='bold')
    ax.ticklabel_format(style='scientific', axis='y', scilimits=(0,0))
    
    # ============ Row 3-4: IL-1β vs IL-6 ============
    
    # Panel E: Physiological IL-1β vs IL-6
    ax = fig.add_subplot(gs[2:4, 0])
    
    phys_il1b_6 = np.concatenate([d['il1b'][:min(len(d['il1b']), len(d['il6']))] 
                                  for d in phys_cells if 'il1b' in d and 'il6' in d])
    phys_il6 = np.concatenate([d['il6'][:min(len(d['il1b']), len(d['il6']))] 
                               for d in phys_cells if 'il1b' in d and 'il6' in d])
    
    plot_contour_with_quadrants(ax, phys_il6, phys_il1b_6,
                               il6_thresh, il1b_thresh,
                               cmap='Blues', title='')
    ax.set_xlabel('IL-6', fontsize=11)
    ax.set_ylabel('IL-1β', fontsize=11)
    ax.text(-0.15, 1.05, 'E', transform=ax.transAxes, fontsize=16, fontweight='bold')
    ax.text(0.5, 1.02, 'Physiological', transform=ax.transAxes, fontsize=11,
           fontweight='bold', ha='center')
    
    # Panel F: Pathological IL-1β vs IL-6
    ax = fig.add_subplot(gs[2:4, 1])
    
    path_il1b_6 = np.concatenate([d['il1b'][:min(len(d['il1b']), len(d['il6']))] 
                                  for d in path_cells if 'il1b' in d and 'il6' in d])
    path_il6 = np.concatenate([d['il6'][:min(len(d['il1b']), len(d['il6']))] 
                               for d in path_cells if 'il1b' in d and 'il6' in d])
    
    plot_contour_with_quadrants(ax, path_il6, path_il1b_6,
                               il6_thresh, il1b_thresh,
                               cmap='Reds', title='')
    ax.set_xlabel('IL-6', fontsize=11)
    ax.set_ylabel('IL-1β', fontsize=11)
    ax.text(-0.15, 1.05, 'F', transform=ax.transAxes, fontsize=16, fontweight='bold')
    ax.text(0.5, 1.02, 'Pathological', transform=ax.transAxes, fontsize=11,
           fontweight='bold', ha='center')
    
    # Panel G: IL-1β bar (repeat for this pair)
    ax = fig.add_subplot(gs[2, 2])
    
    bars = ax.bar(x, [np.mean(phys_il1b_peaks), np.mean(path_il1b_peaks)], 0.6, 
                 yerr=[np.std(phys_il1b_peaks)/np.sqrt(len(phys_il1b_peaks)),
                       np.std(path_il1b_peaks)/np.sqrt(len(path_il1b_peaks))],
                 capsize=5, color=[COLORS['physiological'], COLORS['pathological']],
                 edgecolor='black', linewidth=1)
    
    for i, vals in enumerate([phys_il1b_peaks, path_il1b_peaks]):
        np.random.seed(42)
        jitter = np.random.uniform(-0.1, 0.1, len(vals))
        ax.scatter(i + jitter, vals, c='black', s=40, zorder=5)
    
    _, p = stats.mannwhitneyu(phys_il1b_peaks, path_il1b_peaks)
    y_max = max(np.mean(phys_il1b_peaks), np.mean(path_il1b_peaks)) * 1.3
    add_significance(ax, 0, 1, y_max, p)
    
    ax.set_xticks(x)
    ax.set_xticklabels(['Phys', 'Path'])
    ax.set_ylabel('IL-1β Peak\n(microglia)', fontsize=10)
    ax.text(-0.2, 1.05, 'G', transform=ax.transAxes, fontsize=16, fontweight='bold')
    ax.ticklabel_format(style='scientific', axis='y', scilimits=(0,0))
    
    # Panel H: IL-6 bar
    ax = fig.add_subplot(gs[3, 2])
    
    phys_il6_peaks = [d['il6_peak'] for d in phys_cells if 'il6_peak' in d]
    path_il6_peaks = [d['il6_peak'] for d in path_cells if 'il6_peak' in d]
    
    means = [np.mean(phys_il6_peaks), np.mean(path_il6_peaks)]
    sems = [np.std(phys_il6_peaks)/np.sqrt(len(phys_il6_peaks)),
            np.std(path_il6_peaks)/np.sqrt(len(path_il6_peaks))]
    
    bars = ax.bar(x, means, 0.6, yerr=sems, capsize=5,
                 color=[COLORS['physiological'], COLORS['pathological']],
                 edgecolor='black', linewidth=1)
    
    for i, vals in enumerate([phys_il6_peaks, path_il6_peaks]):
        np.random.seed(42)
        jitter = np.random.uniform(-0.1, 0.1, len(vals))
        ax.scatter(i + jitter, vals, c='black', s=40, zorder=5)
    
    _, p = stats.mannwhitneyu(phys_il6_peaks, path_il6_peaks)
    y_max = max(means) + max(sems) * 2
    add_significance(ax, 0, 1, y_max, p)
    
    ax.set_xticks(x)
    ax.set_xticklabels(['Phys', 'Path'])
    ax.set_ylabel('IL-6 Peak\n(microglia)', fontsize=10)
    ax.text(-0.2, 1.05, 'H', transform=ax.transAxes, fontsize=16, fontweight='bold')
    ax.ticklabel_format(style='scientific', axis='y', scilimits=(0,0))
    
    # Legend
    legend_elements = [
        Patch(facecolor=COLORS['physiological'], edgecolor='black', label='Physiological (n=3)'),
        Patch(facecolor=COLORS['pathological'], edgecolor='black', label='Pathological (n=3)'),
    ]
    fig.legend(handles=legend_elements, loc='upper center', bbox_to_anchor=(0.5, 0.02),
              ncol=2, frameon=False, fontsize=11)
    
    plt.tight_layout(rect=[0, 0.03, 1, 1])
    
    out_file = os.path.join(OUTPUT_DIR, 'Figure_Flow_Complete_8panel.png')
    fig.savefig(out_file, dpi=300, bbox_inches='tight', facecolor='white')
    fig.savefig(out_file.replace('.png', '.pdf'), bbox_inches='tight')
    plt.close()
    print(f"  Saved: {out_file}")

# =============================================================================
# FIGURE 4: ALL 3 CYTOKINE PAIRS
# =============================================================================

def create_all_cytokine_pairs():
    """All cytokine pair combinations for all cells."""
    
    all_data = extract_all_data()
    
    # 6 rows (cells) x 3 columns (cytokine pairs)
    fig, axes = plt.subplots(6, 4, figsize=(16, 18), facecolor='white')
    
    # Global thresholds
    all_il1b = np.concatenate([d['il1b'] for d in all_data if 'il1b' in d])
    all_il6 = np.concatenate([d['il6'] for d in all_data if 'il6' in d])
    all_tnfa = np.concatenate([d['tnfa'] for d in all_data if 'tnfa' in d])
    
    il1b_thresh = np.percentile(all_il1b, 50)
    il6_thresh = np.percentile(all_il6, 50)
    tnfa_thresh = np.percentile(all_tnfa, 50)
    
    pairs = [
        ('tnfa', 'il1b', 'TNF-α', 'IL-1β', tnfa_thresh, il1b_thresh),
        ('il6', 'il1b', 'IL-6', 'IL-1β', il6_thresh, il1b_thresh),
        ('tnfa', 'il6', 'TNF-α', 'IL-6', tnfa_thresh, il6_thresh),
    ]
    
    # Order: physiological first, then pathological
    ordered_data = [d for d in all_data if d['group'] == 'physiological'] + \
                   [d for d in all_data if d['group'] == 'pathological']
    
    for row, d in enumerate(ordered_data):
        cmap = 'Blues' if d['group'] == 'physiological' else 'Reds'
        
        for col, (x_key, y_key, x_label, y_label, x_th, y_th) in enumerate(pairs):
            ax = axes[row, col]
            
            if x_key in d and y_key in d:
                x_data = d[x_key]
                y_data = d[y_key]
                min_len = min(len(x_data), len(y_data))
                
                q2 = plot_contour_with_quadrants(ax, x_data[:min_len], y_data[:min_len],
                                                x_th, y_th, cmap=cmap, title='')
            
            ax.set_xlabel(x_label, fontsize=8)
            
            if col == 0:
                group_label = 'Phys' if d['group'] == 'physiological' else 'Path'
                ax.set_ylabel(f"{d['name']}\n({group_label})\n{y_label}", fontsize=8)
            else:
                ax.set_ylabel(y_label, fontsize=8)
            
            if row == 0:
                ax.set_title(f'{x_label} vs {y_label}', fontsize=10, fontweight='bold')
    
    # Last column: summary bar charts
    for row in range(6):
        ax = axes[row, 3]
        ax.axis('off')
    
    # Add summary bar charts in last column
    # IL-1β
    ax = axes[0, 3]
    ax.axis('on')
    
    phys_peaks = [d['il1b_peak'] for d in all_data if d['group'] == 'physiological' and 'il1b_peak' in d]
    path_peaks = [d['il1b_peak'] for d in all_data if d['group'] == 'pathological' and 'il1b_peak' in d]
    
    ax.bar([0, 1], [np.mean(phys_peaks), np.mean(path_peaks)], 0.6,
          color=[COLORS['physiological'], COLORS['pathological']], edgecolor='black')
    ax.set_xticks([0, 1])
    ax.set_xticklabels(['Phys', 'Path'], fontsize=8)
    ax.set_ylabel('IL-1β Peak', fontsize=8)
    ax.set_title('IL-1β', fontsize=10, fontweight='bold')
    ax.ticklabel_format(style='scientific', axis='y', scilimits=(0,0))
    
    # IL-6
    ax = axes[2, 3]
    ax.axis('on')
    
    phys_peaks = [d['il6_peak'] for d in all_data if d['group'] == 'physiological' and 'il6_peak' in d]
    path_peaks = [d['il6_peak'] for d in all_data if d['group'] == 'pathological' and 'il6_peak' in d]
    
    ax.bar([0, 1], [np.mean(phys_peaks), np.mean(path_peaks)], 0.6,
          color=[COLORS['physiological'], COLORS['pathological']], edgecolor='black')
    ax.set_xticks([0, 1])
    ax.set_xticklabels(['Phys', 'Path'], fontsize=8)
    ax.set_ylabel('IL-6 Peak', fontsize=8)
    ax.set_title('IL-6', fontsize=10, fontweight='bold')
    ax.ticklabel_format(style='scientific', axis='y', scilimits=(0,0))
    
    # TNF-α
    ax = axes[4, 3]
    ax.axis('on')
    
    phys_peaks = [d['tnfa_peak'] for d in all_data if d['group'] == 'physiological' and 'tnfa_peak' in d]
    path_peaks = [d['tnfa_peak'] for d in all_data if d['group'] == 'pathological' and 'tnfa_peak' in d]
    
    ax.bar([0, 1], [np.mean(phys_peaks), np.mean(path_peaks)], 0.6,
          color=[COLORS['physiological'], COLORS['pathological']], edgecolor='black')
    ax.set_xticks([0, 1])
    ax.set_xticklabels(['Phys', 'Path'], fontsize=8)
    ax.set_ylabel('TNF-α Peak', fontsize=8)
    ax.set_title('TNF-α', fontsize=10, fontweight='bold')
    ax.ticklabel_format(style='scientific', axis='y', scilimits=(0,0))
    
    fig.suptitle('Cytokine Co-expression: All Cells × All Pairs', fontsize=14, fontweight='bold')
    
    plt.tight_layout()
    
    out_file = os.path.join(OUTPUT_DIR, 'Figure_AllCells_AllPairs.png')
    fig.savefig(out_file, dpi=300, bbox_inches='tight', facecolor='white')
    fig.savefig(out_file.replace('.png', '.pdf'), bbox_inches='tight')
    plt.close()
    print(f"  Saved: {out_file}")

# =============================================================================
# RUN
# =============================================================================

if __name__ == "__main__":
    print("="*60)
    print("COMPLETE FLOW CYTOMETRY FIGURES")
    print("="*60)
    
    os.makedirs(OUTPUT_DIR, exist_ok=True)
    
    print("\n[1] All cells IL-1β vs TNF-α...")
    create_all_cells_il1b_tnfa()
    
    print("\n[2] All cells IL-1β vs IL-6...")
    create_all_cells_il1b_il6()
    
    print("\n[3] Complete 8-panel figure...")
    create_complete_figure()
    
    print("\n[4] All cells × All cytokine pairs...")
    create_all_cytokine_pairs()
    
    print("\n" + "="*60)
    print("DONE!")
    print("="*60)