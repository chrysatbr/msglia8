# -*- coding: utf-8 -*-
"""
Created on Mon Mar 16 16:53:20 2026

@author: xrysa
"""

# -*- coding: utf-8 -*-
"""
Created on Thu Mar 12 13:33:33 2026

@author: xrysa
"""

"""
TRPC1_Fig1.py  —  v3
=====================
Nature-quality figure: TRPC1-mediated SOCE in activated vs rested microglia

3×3 GRID LAYOUT:
  Row 1:  a (TNF-α)          b (TRPC1 expr)      c (Open prob)
  Row 2:  d (NF-κB/NFAT)     e (ICAM-1)          g (I_TRPC1)
  Row 3:  f spanning all 3 columns — 3 stacked sub-panels: I_Ca / I_Na / I_K

Usage : python TRPC1_Fig1.py
Output: TRPC1_Fig1.pdf
        TRPC1_Fig1.png
"""

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import matplotlib.ticker
from matplotlib.ticker import AutoMinorLocator, MaxNLocator
from matplotlib.lines import Line2D
import warnings
warnings.filterwarnings('ignore')

# ── PATHS ─────────────────────────────────────────────────────────────────────
PATH_ACT = r"C:\Users\xrysa\msglia7\Results trpc1\TRPC1_microglia_dynamics_activated.txt"
PATH_RST = r"C:\Users\xrysa\msglia7\Results trpc1\TRPC1_microglia_dynamics_rested.txt"

OUT_PNG  = r"C:\Users\xrysa\msglia7\Results trpc1\TRPC1_Fig1.png"

# ── NATURE STYLE ──────────────────────────────────────────────────────────────
matplotlib.rcParams.update({
    'font.family':          'sans-serif',
    'font.sans-serif':      ['DejaVu Sans'],
    'font.size':            7,
    'axes.labelsize':       7,
    'axes.titlesize':       7,
    'xtick.labelsize':      6,
    'ytick.labelsize':      6,
    'axes.linewidth':       0.5,
    'xtick.major.width':    0.5,
    'ytick.major.width':    0.5,
    'xtick.minor.width':    0.35,
    'ytick.minor.width':    0.35,
    'xtick.major.size':     3.0,
    'ytick.major.size':     3.0,
    'xtick.minor.size':     1.5,
    'ytick.minor.size':     1.5,
    'xtick.direction':      'out',
    'ytick.direction':      'out',
    'lines.linewidth':      1.0,
    'axes.spines.top':      False,
    'axes.spines.right':    False,
    'legend.fontsize':      6,
    'legend.frameon':       False,
    'legend.handlelength':  1.4,
    'legend.handletextpad': 0.4,
    'legend.labelspacing':  0.25,
    'pdf.fonttype':         42,
    'ps.fonttype':          42,
})

COL_ACT  = '#B03A2E'
COL_RST  = '#1A5276'
COL_NFAT = '#6C3483'
COL_INA  = '#1A5276'
COL_IK   = '#117A65'

# ── LOAD ──────────────────────────────────────────────────────────────────────
COLS = ['time','TNFa','TRPC1_expr','open_prob','STIM1','ER_Ca',
        'NFkB','NFAT','CDI','Cldn5','ICAM1','CCL2','ica','ina','ik','itrpc1']

def load(path):
    df = pd.read_csv(path, comment='#', sep=r'\s+', header=None, names=COLS)
    # Convert time to hours (original data in milliseconds for neuron simulation)
    # For TRPC1 dynamics visualization, time is shown in hours
    df['time_h'] = df['time'] / 60.0  # Assuming data is in minutes
    return df

act = load(PATH_ACT)
rst = load(PATH_RST)
n   = min(len(act), len(rst))
act = act.iloc[:n].reset_index(drop=True)
rst = rst.iloc[:n].reset_index(drop=True)

step = max(1, n // 700)
a    = act.iloc[::step].reset_index(drop=True)
r    = rst.iloc[::step].reset_index(drop=True)
t    = a['time_h'].values
T    = t[-1]

T_ONSET = 100 / 60   # stimulus onset in hours

# ── FIGURE SIZE ───────────────────────────────────────────────────────────────
# Nature full-page width = 183 mm; double-column = 183 mm
# Row 3 (panel f with 3 sub-panels) gets 3x the height of rows 1-2
MM = 1 / 25.4
W  = 183 * MM
H  = 160 * MM      # total height — adjust if needed

fig = plt.figure(figsize=(W, H), facecolor='white')

# ── OUTER GRID: 3 rows × 3 cols ───────────────────────────────────────────────
# Row 0: a b c  (height 1)
# Row 1: d e g  (height 1)
# Row 2: f f f  (height 3  — 3 stacked sub-panels inside)
gs = gridspec.GridSpec(
    3, 3,
    figure        = fig,
    hspace        = 0.45,
    wspace        = 0.52,
    left          = 0.09,
    right         = 0.97,
    top           = 0.95,
    bottom        = 0.09,
    height_ratios = [1, 1, 1],
)

# Row 1 panels
ax_a = fig.add_subplot(gs[0, 0])
ax_b = fig.add_subplot(gs[0, 1])
ax_c = fig.add_subplot(gs[0, 2])

# Row 2 panels
ax_d = fig.add_subplot(gs[1, 0])
ax_e = fig.add_subplot(gs[1, 1])
ax_g = fig.add_subplot(gs[1, 2])

# Row 3: panel f spans all 3 columns, split internally into 3 side-by-side sub-panels
gs_f = gridspec.GridSpecFromSubplotSpec(
    1, 3,
    subplot_spec = gs[2, :],   # span all 3 columns
    wspace       = 0.52,
)
ax_f = [fig.add_subplot(gs_f[0, i]) for i in range(3)]

# ── HELPERS ───────────────────────────────────────────────────────────────────
def _spine(ax, xlim=(0, None)):
    xmax = xlim[1] if xlim[1] is not None else T
    ax.spines['left'].set_color('#333')
    ax.spines['bottom'].set_color('#333')
    ax.tick_params(which='both', direction='out', colors='#333')
    ax.xaxis.set_minor_locator(AutoMinorLocator(2))
    ax.yaxis.set_minor_locator(AutoMinorLocator(2))
    ax.set_xlim(0, xmax)
    ax.spines['bottom'].set_bounds(0, xmax)

def hide_x(ax):
    ax.tick_params(axis='x', which='both', bottom=False, labelbottom=False)
    ax.spines['bottom'].set_visible(False)

def label_panel(ax, letter):
    ax.text(-0.22, 1.06, letter, transform=ax.transAxes,
            fontsize=9, fontweight='bold', va='top', ha='left')

def add_xlabel(ax):
    ax.set_xlabel('Time (h)', labelpad=3)

def vline(ax):
    ax.axvline(T_ONSET, color='#BBBBBB', lw=0.5, ls=':', zorder=0)

def pair(ax, ya, yr, ca=COL_ACT, cr=COL_RST):
    ax.plot(t, yr, color=cr, lw=1.0, ls='--', alpha=0.85, zorder=2)
    ax.plot(t, ya, color=ca, lw=1.0, zorder=3)
    ax.fill_between(t, ya, yr,
                    where=(ya >= yr), interpolate=True,
                    color=ca, alpha=0.10, zorder=1)
    ax.fill_between(t, ya, yr,
                    where=(ya <  yr), interpolate=True,
                    color=cr, alpha=0.10, zorder=1)

# ── PANEL a: TNF-α ────────────────────────────────────────────────────────────
pair(ax_a, a['TNFa'].values, r['TNFa'].values)
_spine(ax_a)
ax_a.set_ylim(-0.3, 8.5)
ax_a.set_yticks([0, 2, 4, 6, 8])
ax_a.set_ylabel('TNF-α\n(pg ml⁻¹)', labelpad=3)
hide_x(ax_a)
vline(ax_a)
label_panel(ax_a, 'a')

# legend helper
def act_rst_legend(ax, ncol=2, loc='upper right'):
    ax.legend(handles=[
        Line2D([0],[0], color=COL_ACT, lw=1.0, ls='-',  label='Activated'),
        Line2D([0],[0], color=COL_RST, lw=1.0, ls='--', label='Rested'),
    ], loc=loc, ncol=ncol, columnspacing=0.6, bbox_to_anchor=(1.0, 1.0))

act_rst_legend(ax_a)

# stimulus onset label
ax_a.text(T_ONSET + 1.8, 7.2, 'Stimulus\nonset',
          fontsize=5, color='#999', va='top', ha='left', linespacing=1.3)

# ── PANEL b: TRPC1 expression ─────────────────────────────────────────────────
pair(ax_b, a['TRPC1_expr'].values, r['TRPC1_expr'].values)
_spine(ax_b)
ax_b.set_ylim(0.85, 3.0)
ax_b.set_yticks([1.0, 1.5, 2.0, 2.5])
ax_b.set_ylabel('TRPC1\nexpr. (a.u.)', labelpad=3)
hide_x(ax_b)
vline(ax_b)
label_panel(ax_b, 'b')

t_pk = act.loc[act['TRPC1_expr'].idxmax(), 'time_h']
y_pk = act['TRPC1_expr'].max()
act_rst_legend(ax_b)
ax_b.text(t_pk + 1.0, y_pk , '5×',
          fontsize=5.5, color=COL_ACT, va='center', ha='left')

# ── PANEL c: Open probability ─────────────────────────────────────────────────
pair(ax_c, a['open_prob'].values, r['open_prob'].values)
_spine(ax_c)
ax_c.set_ylim(-0.004, 0.17)  # FIXED: Increased from 0.16 to 0.17 for more space
ax_c.set_yticks([0, 0.04, 0.08, 0.12, 0.16])  # FIXED: Added 0.16 tick
ax_c.set_ylabel('Open\nprobability', labelpad=3)
hide_x(ax_c)
vline(ax_c)
label_panel(ax_c, 'c')

t_pk = act.loc[act['open_prob'].idxmax(), 'time_h']
y_pk = act['open_prob'].max()
act_rst_legend(ax_c, loc='upper right')
ax_c.text(t_pk + 1.5, y_pk - 0.005, '10×',  # FIXED: Better positioning
          fontsize=5.5, color=COL_ACT, va='center', ha='left')

# ── PANEL d: NFkB + NFAT (dual y-axis) ───────────────────────────────────────
ax_d2 = ax_d.twinx()
ax_d2.spines['top'].set_visible(False)
ax_d2.spines['right'].set_color('#888')
ax_d2.spines['right'].set_linewidth(0.5)
ax_d2.spines['bottom'].set_visible(False)
ax_d2.tick_params(labelsize=6, direction='out', which='both',
                  color='#888', labelcolor=COL_NFAT)
ax_d2.yaxis.set_minor_locator(AutoMinorLocator(2))

ax_d.plot(t, r['NFkB'].values, color=COL_ACT, lw=1.0, ls='--', alpha=0.85, zorder=2)
ax_d.plot(t, a['NFkB'].values, color=COL_ACT, lw=1.0, zorder=3)
ax_d.fill_between(t, a['NFkB'].values, r['NFkB'].values,
                  color=COL_ACT, alpha=0.10, zorder=1)

ax_d2.plot(t, r['NFAT'].values, color=COL_NFAT, lw=1.0, ls='--', alpha=0.85, zorder=2)
ax_d2.plot(t, a['NFAT'].values, color=COL_NFAT, lw=1.0, zorder=3)

_spine(ax_d)
ax_d.set_ylim(-0.003, 0.135)  # FIXED: Increased from 0.125 to 0.135 for more space
ax_d.set_yticks([0, 0.03, 0.06, 0.09, 0.12])
ax_d.set_ylabel('NF-κB (a.u.)', labelpad=3)
ax_d2.set_ylim(-0.0003, 0.0135)  # FIXED: Increased from 0.0125 to 0.0135 for more space
ax_d2.set_yticks([0, 0.003, 0.006, 0.009, 0.012])
ax_d2.set_ylabel('NFAT (a.u.)', labelpad=4, color=COL_NFAT)
hide_x(ax_d)
vline(ax_d)
label_panel(ax_d, 'd')

leg_d = [Line2D([0],[0], color=COL_ACT,  lw=1.0, ls='-',  label='NF-κB act.'),
         Line2D([0],[0], color=COL_ACT,  lw=1.0, ls='--', label='NF-κB rest.'),
         Line2D([0],[0], color=COL_NFAT, lw=1.0, ls='-',  label='NFAT act.'),
         Line2D([0],[0], color=COL_NFAT, lw=1.0, ls='--', label='NFAT rest.')]
ax_d.legend(handles=leg_d, loc='upper right', ncol=2, columnspacing=0.5)

# ── PANEL e: ICAM-1 ───────────────────────────────────────────────────────────
pair(ax_e, a['ICAM1'].values, r['ICAM1'].values)
_spine(ax_e)
ax_e.set_ylim(-0.15, 4.8)
ax_e.set_yticks([0, 1, 2, 3, 4])
ax_e.set_ylabel('ICAM-1 (a.u.)', labelpad=3)
hide_x(ax_e)
vline(ax_e)
label_panel(ax_e, 'e')
act_rst_legend(ax_e)

t_tnfa = act.loc[act['TNFa'].idxmax(),  'time_h']
t_icam = act.loc[act['ICAM1'].idxmax(), 'time_h']
y_arr  = 4.0
ax_e.annotate('', xy=(t_icam, y_arr), xytext=(t_tnfa + 3.0 , y_arr - 0.3),
              arrowprops=dict(arrowstyle='<->', color='#444',
                              lw=0.7, mutation_scale=5))
ax_e.text((t_tnfa + 3.0 + t_icam) / 2 + 3.2, y_arr,
          f'Δt ≈ {t_icam - t_tnfa:.0f} h lag',
          fontsize=5.5, color='#444', ha='center', va='bottom')
 

# ── PANEL g: I_TRPC1 ─────────────────────────────────────────────────────────
pair(ax_g, a['itrpc1'].values, r['itrpc1'].values)
_spine(ax_g)
ax_g.axhline(0, color='#CCCCCC', lw=0.4, zorder=0)
ax_g.set_ylabel('I$_{TRPC1}$\n(mA cm⁻²)', labelpad=3)
ax_g.yaxis.set_major_locator(MaxNLocator(nbins=4, prune='both'))
# REMOVED: add_xlabel(ax_g)  # Hide Time label
hide_x(ax_g)  # Hide x-axis completely
vline(ax_g)
label_panel(ax_g, 'f')
act_rst_legend(ax_g)

# ── PANEL f: I_Ca / I_Na / I_K  (3 stacked, full width) ──────────────────────
current_specs = [
    # (col,   color_act,  color_rst,  ylabel,               panel_letter)
    ('ica',   COL_ACT,    COL_RST,    'I$_{Ca}$\n(mA cm⁻²)', 'g'),
    ('ina',   COL_ACT,    COL_RST,    'I$_{Na}$\n(mA cm⁻²)', None),
    ('ik',    COL_ACT,    COL_RST,    'I$_{K}$\n(mA cm⁻²)',  None),
]

for i, (col, ca, cr, ylabel, letter) in enumerate(current_specs):
    ax = ax_f[i]
    ya = a[col].values
    yr = r[col].values

    ax.plot(t, yr, color=cr,  lw=1.0, ls='--', alpha=0.85, zorder=2)
    ax.plot(t, ya, color=ca,  lw=1.0, zorder=3)
    ax.fill_between(t, ya, yr,
                    where=(ya >= yr), interpolate=True,
                    color=ca, alpha=0.10, zorder=1)
    ax.fill_between(t, ya, yr,
                    where=(ya <  yr), interpolate=True,
                    color=cr, alpha=0.10, zorder=1)
    ax.axhline(0, color='#CCCCCC', lw=0.4, zorder=0)

    _spine(ax)
    ax.set_ylabel(ylabel, labelpad=4, multialignment='center')
    ax.yaxis.set_major_locator(MaxNLocator(nbins=3, prune='both'))
    # REMOVED: add_xlabel(ax)  # Hide Time label
    hide_x(ax)  # Hide x-axis completely
    vline(ax)

    if letter:
        label_panel(ax, letter)

# legend on leftmost sub-panel of f - positioned lower to avoid overlap
leg_f = [
    Line2D([0],[0], color=COL_ACT, lw=1.0, ls='-',  label='Activated'),
    Line2D([0],[0], color=COL_RST, lw=1.0, ls='--', label='Rested'),
]
# Place legend in upper right but with manual positioning to avoid data overlap
ax_f[0].legend(handles=leg_f, loc='upper right', ncol=1,
               columnspacing=0.5, handlelength=1.0, 
               bbox_to_anchor=(1.0, 0.85))  # Lower position
ax_f[1].legend(handles=leg_f, loc='upper right', ncol=1,
               columnspacing=0.5, handlelength=1.0,
               bbox_to_anchor=(1.0, 0.85))  # Lower position
ax_f[2].legend(handles=leg_f, loc='upper right', ncol=1,
               columnspacing=0.5, handlelength=1.0,
               bbox_to_anchor=(1.0, 0.85))  # Lower position

# ── SAVE ──────────────────────────────────────────────────────────────────────

fig.savefig(OUT_PNG, dpi=300, bbox_inches='tight',
            facecolor='white', format='png')
print(f"Saved:\n  {OUT_PNG}")
plt.close()