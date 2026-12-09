# -*- coding: utf-8 -*-
"""
TRPC6_Fig1.py
=============
Nature-quality figure: TRPC6 DAG-gated channel in activated vs rested microglia

3x3 GRID:
  Row 1:  a (TNF-a)          b (TRPC6 expr)      c (Open prob)
  Row 2:  d (NF-kB/NFAT)     e (ICAM-1)          f (I_TRPC6)
  Row 3:  g — 3 side-by-side sub-panels: I_Ca / I_Na / I_K
"""

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.ticker import AutoMinorLocator, MaxNLocator
from matplotlib.lines import Line2D
import warnings
warnings.filterwarnings('ignore')

# -- PATHS --
PATH_ACT = r"C:\Users\xrysa\msglia7\Results trpc6\TRPC6_microglia_dynamics_activated.txt"
PATH_RST = r"C:\Users\xrysa\msglia7\Results trpc6\TRPC6_microglia_dynamics_rested.txt"
OUT_PNG  = r"C:\Users\xrysa\msglia7\Results trpc6\TRPC6_Fig1.png"
# -- STYLE --
matplotlib.rcParams.update({
    'font.family': 'sans-serif', 'font.sans-serif': ['DejaVu Sans'],
    'font.size': 7, 'axes.labelsize': 7, 'axes.titlesize': 7,
    'xtick.labelsize': 6, 'ytick.labelsize': 6,
    'axes.linewidth': 0.5,
    'xtick.major.width': 0.5, 'ytick.major.width': 0.5,
    'xtick.minor.width': 0.35, 'ytick.minor.width': 0.35,
    'xtick.major.size': 3.0, 'ytick.major.size': 3.0,
    'xtick.minor.size': 1.5, 'ytick.minor.size': 1.5,
    'xtick.direction': 'out', 'ytick.direction': 'out',
    'lines.linewidth': 1.0,
    'axes.spines.top': False, 'axes.spines.right': False,
    'legend.fontsize': 6, 'legend.frameon': False,
    'legend.handlelength': 1.4, 'legend.handletextpad': 0.4,
    'legend.labelspacing': 0.25,
    'pdf.fonttype': 42, 'ps.fonttype': 42,
})

COL_ACT  = '#B03A2E'
COL_RST  = '#1A5276'
COL_NFAT = '#6C3483'
COL_INA  = '#1A5276'
COL_IK   = '#117A65'

# -- LOAD --
COLS = ['time','TNFa','TRPC6_expr','open_prob','DAG','ER_Ca',
        'NFkB','NFAT','CDI','Cldn5','ICAM1','CCL2','ica','ina','ik','itrpc6']

def load(path):
    df = pd.read_csv(path, comment='#', sep=r'\s+', header=None, names=COLS)
    df['time_h'] = df['time'] / 60.0
    return df

act = load(PATH_ACT)
rst = load(PATH_RST)
n   = min(len(act), len(rst))
act, rst = act.iloc[:n].reset_index(drop=True), rst.iloc[:n].reset_index(drop=True)

step = max(1, n // 700)
a = act.iloc[::step].reset_index(drop=True)
r = rst.iloc[::step].reset_index(drop=True)
t = a['time_h'].values
T = t[-1]
T_ONSET = 100 / 60

# -- FIGURE --
MM = 1 / 25.4
fig = plt.figure(figsize=(183*MM, 155*MM), facecolor='white')

gs = gridspec.GridSpec(3, 3, figure=fig,
    hspace=0.50, wspace=0.52,
    left=0.09, right=0.97, top=0.96, bottom=0.07,
    height_ratios=[1, 1, 1])

ax_a = fig.add_subplot(gs[0, 0])
ax_b = fig.add_subplot(gs[0, 1])
ax_c = fig.add_subplot(gs[0, 2])
ax_d = fig.add_subplot(gs[1, 0])
ax_e = fig.add_subplot(gs[1, 1])
ax_f = fig.add_subplot(gs[1, 2])

gs_g = gridspec.GridSpecFromSubplotSpec(1, 3, subplot_spec=gs[2, :], wspace=0.52)
ax_g = [fig.add_subplot(gs_g[0, i]) for i in range(3)]

# -- HELPERS --
def _spine(ax):
    ax.spines['left'].set_color('#333')
    ax.spines['bottom'].set_color('#333')
    ax.tick_params(which='both', direction='out', colors='#333')
    ax.xaxis.set_minor_locator(AutoMinorLocator(2))
    ax.yaxis.set_minor_locator(AutoMinorLocator(2))
    ax.set_xlim(0, T)

def auto_y(ax, *arrays, pad=0.08):
    vals = np.concatenate([v for v in arrays if len(v) > 0])
    lo, hi = np.nanmin(vals), np.nanmax(vals)
    rng = hi - lo if hi > lo else 1
    ax.set_ylim(lo - pad*rng, hi + pad*rng)
    ax.yaxis.set_major_locator(MaxNLocator(nbins=4, prune='both'))

def hide_x(ax):
    ax.tick_params(axis='x', which='both', bottom=False, labelbottom=False)
    ax.spines['bottom'].set_visible(False)

def label_panel(ax, letter):
    ax.text(-0.22, 1.06, letter, transform=ax.transAxes,
            fontsize=9, fontweight='bold', va='top', ha='left')

def vline(ax):
    ax.axvline(T_ONSET, color='#BBBBBB', lw=0.5, ls=':', zorder=0)

def pair(ax, ya, yr, ca=COL_ACT, cr=COL_RST):
    ax.plot(t, yr, color=cr, lw=1.0, ls='--', alpha=0.85, zorder=2)
    ax.plot(t, ya, color=ca, lw=1.0, zorder=3)
    ax.fill_between(t, ya, yr, where=(ya >= yr), interpolate=True,
                    color=ca, alpha=0.10, zorder=1)
    ax.fill_between(t, ya, yr, where=(ya <  yr), interpolate=True,
                    color=cr, alpha=0.10, zorder=1)

def act_rst_legend(ax):
    ax.legend(handles=[
        Line2D([0],[0], color=COL_ACT, lw=1.0, ls='-',  label='Activated'),
        Line2D([0],[0], color=COL_RST, lw=1.0, ls='--', label='Rested'),
    ], loc='upper right', ncol=2, columnspacing=0.6)

# -- a: TNF-a --
pair(ax_a, a['TNFa'].values, r['TNFa'].values)
_spine(ax_a); auto_y(ax_a, a['TNFa'].values, r['TNFa'].values)
ax_a.set_ylabel('TNF-\u03b1\n(pg ml\u207b\xb9)', labelpad=3)
hide_x(ax_a); vline(ax_a); label_panel(ax_a, 'a')
act_rst_legend(ax_a)
ax_a.text(T_ONSET + T*0.02, ax_a.get_ylim()[1]*0.92, 'Stimulus\nonset',
          fontsize=5, color='#999', va='top', ha='left', linespacing=1.3)

# -- b: TRPC6 expression --
pair(ax_b, a['TRPC6_expr'].values, r['TRPC6_expr'].values)
_spine(ax_b); auto_y(ax_b, a['TRPC6_expr'].values, r['TRPC6_expr'].values)
ax_b.set_ylabel('TRPC6\nexpr. (a.u.)', labelpad=3)
hide_x(ax_b); vline(ax_b); label_panel(ax_b, 'b')
act_rst_legend(ax_b)
t_pk = a.loc[a['TRPC6_expr'].idxmax(), 'time_h']
y_pk = a['TRPC6_expr'].max()
y0 = r['TRPC6_expr'].iloc[0]
if y0 > 0:
    ax_b.text(t_pk + T*0.03, y_pk, f'{y_pk/y0:.0f}\u00d7',
              fontsize=5.5, color=COL_ACT, va='center', ha='left')

# -- c: Open probability --
pair(ax_c, a['open_prob'].values, r['open_prob'].values)
_spine(ax_c); auto_y(ax_c, a['open_prob'].values, r['open_prob'].values)
ax_c.set_ylabel('Open\nprobability', labelpad=3)
hide_x(ax_c); vline(ax_c); label_panel(ax_c, 'c')
act_rst_legend(ax_c)
pk_a = a['open_prob'].max()
pk_r = r['open_prob'].max()
if pk_r > 1e-6:
    t_pk = a.loc[a['open_prob'].idxmax(), 'time_h']
    ax_c.text(t_pk + T*0.02, pk_a, f'{pk_a/pk_r:.0f}\u00d7',
              fontsize=5.5, color=COL_ACT, va='center', ha='left')

# -- d: NFkB + NFAT --
ax_d2 = ax_d.twinx()
ax_d2.spines['top'].set_visible(False)
ax_d2.spines['right'].set_color('#888')
ax_d2.spines['right'].set_linewidth(0.5)
ax_d2.tick_params(labelsize=6, direction='out', which='both',
                  color='#888', labelcolor=COL_NFAT)
ax_d2.yaxis.set_minor_locator(AutoMinorLocator(2))

ax_d.plot(t, r['NFkB'].values, color=COL_ACT, lw=1.0, ls='--', alpha=0.85)
ax_d.plot(t, a['NFkB'].values, color=COL_ACT, lw=1.0)
ax_d.fill_between(t, a['NFkB'].values, r['NFkB'].values, color=COL_ACT, alpha=0.10)
ax_d2.plot(t, r['NFAT'].values, color=COL_NFAT, lw=1.0, ls='--', alpha=0.85)
ax_d2.plot(t, a['NFAT'].values, color=COL_NFAT, lw=1.0)

_spine(ax_d); auto_y(ax_d, a['NFkB'].values, r['NFkB'].values)
ax_d.set_ylabel('NF-\u03baB (a.u.)', labelpad=3)
nfat_all = np.concatenate([a['NFAT'].values, r['NFAT'].values])
nlo, nhi = np.nanmin(nfat_all), np.nanmax(nfat_all)
nrng = nhi - nlo if nhi > nlo else 1
ax_d2.set_ylim(nlo - 0.08*nrng, nhi + 0.08*nrng)
ax_d2.yaxis.set_major_locator(MaxNLocator(nbins=4, prune='both'))
ax_d2.set_ylabel('NFAT (a.u.)', labelpad=4, color=COL_NFAT)
hide_x(ax_d); vline(ax_d); label_panel(ax_d, 'd')

leg_d = [Line2D([0],[0], color=COL_ACT,  lw=1.0, ls='-',  label='NF-\u03baB act.'),
         Line2D([0],[0], color=COL_ACT,  lw=1.0, ls='--', label='NF-\u03baB rest.'),
         Line2D([0],[0], color=COL_NFAT, lw=1.0, ls='-',  label='NFAT act.'),
         Line2D([0],[0], color=COL_NFAT, lw=1.0, ls='--', label='NFAT rest.')]
ax_d.legend(handles=leg_d, loc='upper right', ncol=2, columnspacing=0.5)

# -- e: ICAM-1 --
pair(ax_e, a['ICAM1'].values, r['ICAM1'].values)
_spine(ax_e); auto_y(ax_e, a['ICAM1'].values, r['ICAM1'].values)
ax_e.set_ylabel('ICAM-1 (a.u.)', labelpad=3)
hide_x(ax_e); vline(ax_e); label_panel(ax_e, 'e')
act_rst_legend(ax_e)

t_tnfa = act.loc[act['TNFa'].idxmax(), 'time_h']
t_icam = act.loc[act['ICAM1'].idxmax(), 'time_h']
lag_h = t_icam - t_tnfa
if lag_h > 1:
    ylim = ax_e.get_ylim()
    y_arr = ylim[0] + (ylim[1]-ylim[0])*0.88
    #ax_e.annotate('', xy=(t_icam, y_arr), xytext=(t_tnfa + T*0.02, y_arr),
                  #arrowprops=dict(arrowstyle='<->', color='#444', lw=0.7, mutation_scale=5))
    ax_e.text((t_tnfa + t_icam) / 2 + 3.0, y_arr + (ylim[1]-ylim[0])*0.03,
              f'\u0394t \u2248 {lag_h:.0f} h lag',
              fontsize=5.5, color='#444', ha='center', va='bottom')

# -- f: I_TRPC6 --
pair(ax_f, a['itrpc6'].values, r['itrpc6'].values)
_spine(ax_f)
ax_f.axhline(0, color='#CCCCCC', lw=0.4, zorder=0)
auto_y(ax_f, a['itrpc6'].values, r['itrpc6'].values)
ax_f.set_ylabel('I$_{TRPC6}$\n(mA cm$^{-2}$)', labelpad=3)
#ax_f.set_xlabel('Time (h)', labelpad=3)
hide_x(ax_f)  # Hide x-axis completely
vline(ax_f); label_panel(ax_f, 'f')
act_rst_legend(ax_f)

# -- g: I_Ca / I_Na / I_K --
current_specs = [
    ('ica', COL_ACT, COL_RST,   'I$_{Ca}$\n(mA cm$^{-2}$)', 'g'),
    ('ina', COL_INA, COL_RST,   'I$_{Na}$\n(mA cm$^{-2}$)', None),
    ('ik',  COL_IK,  '#117A65', 'I$_{K}$\n(mA cm$^{-2}$)',  None),
]

for i, (col, ca, cr, ylabel, letter) in enumerate(current_specs):
    ax = ax_g[i]
    ya, yr = a[col].values, r[col].values
    ax.plot(t, yr, color=cr, lw=1.0, ls='--', alpha=0.85, zorder=2)
    ax.plot(t, ya, color=ca, lw=1.0, zorder=3)
    ax.fill_between(t, ya, yr, where=(ya >= yr), interpolate=True,
                    color=ca, alpha=0.10, zorder=1)
    ax.fill_between(t, ya, yr, where=(ya <  yr), interpolate=True,
                    color=cr, alpha=0.10, zorder=1)
    ax.axhline(0, color='#CCCCCC', lw=0.4, zorder=0)
    _spine(ax); auto_y(ax, ya, yr)
    ax.set_ylabel(ylabel, labelpad=4, multialignment='center')
    #ax.set_xlabel('Time (h)', labelpad=3)
    hide_x(ax)  # Hide x-axis completely
    vline(ax)
    if letter:
        label_panel(ax, letter)

leg_g = [
    Line2D([0],[0], color=COL_ACT, lw=1.0, ls='-',  label='I$_{Ca}$ act.'),
    Line2D([0],[0], color=COL_ACT, lw=1.0, ls='--', label='I$_{Ca}$ rest.'),
    Line2D([0],[0], color=COL_INA, lw=1.0, ls='-',  label='I$_{Na}$'),
    Line2D([0],[0], color=COL_IK,  lw=1.0, ls='-',  label='I$_{K}$'),
]
ax_g[0].legend(handles=leg_g, loc='upper right', ncol=2, columnspacing=0.5, handlelength=1.0)
act_rst_legend(ax_g[1])
act_rst_legend(ax_g[2])

# -- SAVE --
fig.savefig(OUT_PNG, dpi=300, bbox_inches='tight', facecolor='white')
print(f"Saved: {OUT_PNG}")
plt.close()
