"""
FUS Single Pulse — Panel A+B
=============================
A: FUS pressure waveform
B: Normalised mechanosensitive channel currents (TRPA1, TRPV4, Piezo1, Piezo2)

x-axis: 0–100 ms  (change XLIM to adjust)

Adjust DATA_FILE and SAVE_DIR before running.
"""

import numpy as np
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.ticker import AutoMinorLocator
import matplotlib

# ── USER CONFIG ────────────────────────────────────────────────────
FUS_FILE    = r"C:/Users/xrysa/msglia8/fus phys/FUS_single_pulse.txt"
SINGLE_FILE = r"C:/Users/xrysa/msglia8/fus phys/single pulse.txt"
SAVE_DIR  = r"C:\Users\xrysa\msglia8\fus phys"
XLIM      = (0, 100)   # ms — change to (0, 400) for wider view
# ──────────────────────────────────────────────────────────────────

matplotlib.rcParams.update({
    "font.family":       "Arial",
    "font.size":         7,
    "axes.labelsize":    6.5,
    "axes.titlesize":    7.5,
    "axes.linewidth":    0.6,
    "axes.spines.top":   False,
    "axes.spines.right": False,
    "xtick.major.width": 0.6,  "ytick.major.width": 0.6,
    "xtick.major.size":  2.5,  "ytick.major.size":  2.5,
    "xtick.minor.width": 0.4,  "ytick.minor.width": 0.4,
    "xtick.minor.size":  1.5,  "ytick.minor.size":  1.5,
    "xtick.direction":   "out","ytick.direction":   "out",
    "legend.frameon":    False, "legend.fontsize":   6,
    "lines.linewidth":   1.3,
    "pdf.fonttype":      42,
    "savefig.dpi":       300,
})


# ── DATA LOADING ───────────────────────────────────────────────────
# FUS_single_pulse.txt columns:
#   0  t(ms)
#   1  V_dend(mV)    2  V_soma(mV)
#   3  P(Pa)         4  Tension(mN/m)
#   5  Ca_dend(mM)   6  Ca_soma(mM)
#   7  ipiezo1_d     8  ipiezo2_d
#   9  itrpv4_d      10 itrpa1_d
#   11 ipiezo1_s     12 ipiezo2_s
#   13 itrpv4_s      14 itrpa1_s
#   15 F_seg         16 i_mech    17 delta_ca

def load(path):
    rows = []
    with open(path, encoding="utf-8") as f:
        for line in f:
            if line.startswith('#') or not line.strip():
                continue
            v = line.strip().split('\t')
            try:
                rows.append([float(x) for x in v])
            except ValueError:
                pass
    return np.array(rows)

import os
# FUS file: 18 columns (see header comments above)
print(f"Loading FUS: {FUS_FILE}")
d_fus = load(FUS_FILE)
t   = d_fus[:, 0]
P   = d_fus[:, 3]
ip1 = -d_fus[:, 7]    # iPiezo1 dendrite (inward = positive)
ip2 = -d_fus[:, 8]    # iPiezo2 dendrite
iv4 = -d_fus[:, 9]    # iTRPV4  dendrite
ia1 = -d_fus[:, 10]   # iTRPA1  dendrite

# single_pulse file: 5 cols (t, iPiezo1, iPiezo2, iTRPV4, iTRPA1)
# loaded for optional overlay use
print(f"Loading single pulse: {SINGLE_FILE}")
d_sp = load(SINGLE_FILE)
# d_sp[:,0]=t  d_sp[:,1]=iPiezo1  d_sp[:,2]=iPiezo2
# d_sp[:,3]=iTRPV4   d_sp[:,4]=iTRPA1

# FUS stimulus window
on_idx  = np.where(np.diff((P > 0).astype(int)) > 0)[0]
off_idx = np.where(np.diff((P > 0).astype(int)) < 0)[0]
stim_on  = float(t[on_idx[0]])  if len(on_idx)  else 0.0
stim_off = float(t[off_idx[-1]]) if len(off_idx) else 0.0
print(f"FUS stimulus: {stim_on}–{stim_off} ms  "
      f"(duration {stim_off-stim_on:.0f} ms, peak {P.max()/1e6:.2f} MPa)")

# ── COLOURS ────────────────────────────────────────────────────────
COL = {
    "p1":   "#1565C0",   # Piezo1 — dark blue
    "p2":   "#42A5F5",   # Piezo2 — light blue
    "v4":   "#C62828",   # TRPV4  — dark red
    "a1":   "#2E7D32",   # TRPA1  — dark green
    "P":    "#4E342E",   # pressure fill — brown
    "stim": "#CFD8DC",   # stimulus window shade
}

# ── HELPERS ────────────────────────────────────────────────────────
def norm(x):
    """Normalise to peak absolute value."""
    pk = np.abs(x).max()
    return x / pk if pk > 0 else x

def polish(ax):
    ax.xaxis.set_minor_locator(AutoMinorLocator(5))
    ax.yaxis.set_minor_locator(AutoMinorLocator(5))
    ax.set_xlim(XLIM)

def stim_shade(ax, include_label=True):
    lbl = f"FUS" if include_label else "_"
    ax.axvspan(stim_on, stim_off,
               color=COL["stim"], alpha=0.35, zorder=0, label=lbl)

# ── FIGURE ─────────────────────────────────────────────────────────
fig = plt.figure(figsize=(3.5, 4.2))
gs  = gridspec.GridSpec(
    2, 1, figure=fig,
    hspace=0.10,
    top=0.92, bottom=0.11, left=0.18, right=0.97,
    height_ratios=[0.65, 1.0],
)

ax_A = fig.add_subplot(gs[0])
ax_B = fig.add_subplot(gs[1], sharex=ax_A)

# ── Panel A: Pressure waveform ────────────────────────────────────
ax_A.fill_between(t, P / 1e6, color=COL["P"], alpha=0.82, zorder=3)
stim_shade(ax_A, include_label=False)
ax_A.set_ylabel("Pressure\n(MPa)", fontsize=6.5, labelpad=2)
# ax_A.text(-0.15, 1.06, r"$\bf{A}$",
#           transform=ax_A.transAxes, fontsize=9.5, va='top')
polish(ax_A)
plt.setp(ax_A.get_xticklabels(), visible=False)

# ── Panel B: Normalised channel currents ─────────────────────────
stim_shade(ax_B, include_label=True)
ax_B.plot(t, norm(ia1), color=COL["a1"], lw=1.8, label="TRPA1",  zorder=4)
ax_B.plot(t, norm(iv4),  color=COL["v4"], lw=1.5, label="TRPV4",  zorder=3)
ax_B.plot(t, norm(ip1),  color=COL["p1"], lw=1.3, label="Piezo1", zorder=3)
ax_B.plot(t, norm(ip2),  color=COL["p2"], lw=1.0, label="Piezo2",
          ls='--', alpha=0.85, zorder=2)
ax_B.axhline(0, color='#ccc', lw=0.4, zorder=0)
ax_B.set_ylabel("Normalised\ncurrent (a.u.)", fontsize=6.5, labelpad=2)
ax_B.set_xlabel("Time (ms)", fontsize=7)

ax_B.legend(
    loc='upper right', ncol=5,
    columnspacing=0.5, handlelength=1.0, handletextpad=0.3,
    fontsize=5.5,
    bbox_to_anchor=(1.0, 1.02), borderaxespad=0, borderpad=0.4,
)
# ax_B.text(-0.30, 1.06, r"$\bf{B}$",
#           transform=ax_B.transAxes, fontsize=9., va='top')
polish(ax_B)

fig.align_ylabels([ax_A, ax_B])

# ── SAVE ──────────────────────────────────────────────────────────
os.makedirs(SAVE_DIR, exist_ok=True)
stem = os.path.join(SAVE_DIR, f"Single_Pulse_{XLIM[0]}-{XLIM[1]}ms")
fig.savefig(stem + ".png", bbox_inches='tight')
#fig.savefig(stem + ".svg", bbox_inches='tight')
#print(f"Saved: {stem}.png / .svg")
plt.show()
