"""
FUS Pulsed — Panel A+B
=======================
A: FUS pressure waveform  (continuous: 1 pulse 50 ms)
B: Normalised mechanosensitive channel currents (TRPA1, TRPV4, Piezo1, Piezo2)

Adjust FUS_FILE, SINGLE_FILE, SAVE_DIR, XLIM before running.
"""

import os
import numpy as np
import matplotlib
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.ticker import AutoMinorLocator

# ── USER CONFIG ────────────────────────────────────────────────────
FUS_FILE    = r"C:\Users\xrysa\msglia8\fus path\FUS_continuous.txt"
SINGLE_FILE = r"C:\Users\xrysa\msglia8\fus path\continous.txt"
SAVE_DIR    = r"C:\Users\xrysa\msglia8\fus path"
XLIM        = (0, 100)   # ms — adjust as needed
# ──────────────────────────────────────────────────────────────────

matplotlib.rcParams.update({
    "font.family":       "Arial",
    "font.size":         7,
    "axes.labelsize":    6.5,
    "axes.linewidth":    0.6,
    "axes.spines.top":   False,
    "axes.spines.right": False,
    "xtick.major.width": 0.6,  "ytick.major.width": 0.6,
    "xtick.major.size":  2.5,  "ytick.major.size":  2.5,
    "xtick.minor.width": 0.4,  "ytick.minor.width": 0.4,
    "xtick.minor.size":  1.5,  "ytick.minor.size":  1.5,
    "xtick.direction":   "out","ytick.direction":   "out",
    "legend.frameon":    False,"legend.fontsize":   6,
    "lines.linewidth":   1.3,
    "pdf.fonttype":      42,
    "savefig.dpi":       300,
})

# ── DATA LOADING ───────────────────────────────────────────────────
# FUS_continuous.txt columns:
#   0=t(ms)  1=V_dend  2=V_soma  3=P(Pa)  4=Tension
#   5=Ca_dend  6=Ca_soma
#   7=ipiezo1_d  8=ipiezo2_d  9=itrpv4_d  10=itrpa1_d
#   11=ipiezo1_s 12=ipiezo2_s 13=itrpv4_s 14=itrpa1_s
#   15=F_seg  16=i_mech  17=delta_ca
#
# continous.txt columns:
#   0=t  1=iPiezo1  2=iPiezo2  3=iTRPV4  4=iTRPA1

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

print(f"Loading FUS: {FUS_FILE}")
d_fus = load(FUS_FILE)
t   = d_fus[:, 0]
P   = d_fus[:, 3]
ip1 = -d_fus[:, 7]    # iPiezo1 dendrite
ip2 = -d_fus[:, 8]    # iPiezo2 dendrite
iv4 = -d_fus[:, 9]    # iTRPV4  dendrite
ia1 = -d_fus[:, 10]   # iTRPA1  dendrite

print(f"Loading single pulse: {SINGLE_FILE}")
d_sp = load(SINGLE_FILE)
# d_sp[:,0]=t  d_sp[:,1]=iPiezo1  d_sp[:,2]=iPiezo2
# d_sp[:,3]=iTRPV4  d_sp[:,4]=iTRPA1

# Detect all pulse windows
on_idx  = np.where(np.diff((P > 0).astype(int)) > 0)[0]
off_idx = np.where(np.diff((P > 0).astype(int)) < 0)[0]
pulses  = [(float(t[a]), float(t[b])) for a, b in zip(on_idx, off_idx)]
print(f"Detected {len(pulses)} pulses:")
for i,(a,b) in enumerate(pulses):
    print(f"  Pulse {i+1}: {a:.0f}–{b:.0f} ms ({b-a:.0f} ms)")

# ── COLOURS ────────────────────────────────────────────────────────
COL = {
    "p1":   "#1565C0",
    "p2":   "#42A5F5",
    "v4":   "#C62828",
    "a1":   "#2E7D32",
    "P":    "#4E342E",
    "stim": "#CFD8DC",
}

# ── HELPERS ────────────────────────────────────────────────────────
def norm(x):
    pk = np.abs(x).max()
    return x / pk if pk > 0 else x

def polish(ax):
    ax.xaxis.set_minor_locator(AutoMinorLocator(5))
    ax.yaxis.set_minor_locator(AutoMinorLocator(5))
    ax.set_xlim(XLIM)

def shade_all_pulses(ax, label_first=True):
    """Shade every pulse window; label only the first."""
    for i, (ton, toff) in enumerate(pulses):
        lbl = f"FUS" if (i == 0 and label_first) else "_"
        ax.axvspan(ton, toff, color=COL["stim"], alpha=0.40, zorder=0, label=lbl)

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
shade_all_pulses(ax_A, label_first=False)
ax_A.set_ylabel("Pressure\n(MPa)", fontsize=6.5, labelpad=2)
polish(ax_A)
plt.setp(ax_A.get_xticklabels(), visible=False)

# ── Panel B: Normalised channel currents ─────────────────────────
shade_all_pulses(ax_B, label_first=True)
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
    columnspacing=0.4, handlelength=0.9, handletextpad=0.2,
    fontsize=5.5,
    bbox_to_anchor=(1.0, 1.02), borderaxespad=0, borderpad=0.3,
)
polish(ax_B)

fig.align_ylabels([ax_A, ax_B])

# ── SAVE ──────────────────────────────────────────────────────────
os.makedirs(SAVE_DIR, exist_ok=True)
stem = os.path.join(SAVE_DIR, f"FUS_continuous")
fig.savefig(stem + ".png", bbox_inches='tight')
# fig.savefig(stem + ".svg", bbox_inches='tight')
# print(f"Saved: {stem}.png / .svg")
plt.show()
