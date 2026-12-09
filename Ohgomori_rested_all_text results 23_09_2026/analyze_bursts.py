import numpy as np
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
import os, glob

BASE = r"C:\Users\xrysa\msglia8\Ohgomori_rested_all_text results 23_09_2026"
OUT  = os.path.join(BASE, "plots_all")
os.makedirs(OUT, exist_ok=True)

plt.rcParams.update({
    "figure.facecolor": "#fafafa", "axes.facecolor": "#ffffff",
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.color": "#e0e0e0", "grid.linewidth": 0.7,
    "axes.labelsize": 10, "axes.titlesize": 10, "axes.titleweight": "semibold",
    "xtick.labelsize": 9, "ytick.labelsize": 9,
    "legend.fontsize": 8.5, "lines.linewidth": 1.4, "font.family": "sans-serif",
})

COL = {
    "t":0,"V_dend":1,"V_soma":2,"P":3,"Td":4,"Ca_dend":5,"Ca_soma":6,
    "ipz1_d":7,"ipz2_d":8,"itrpv4_d":9,"itrpa1_d":10,
    "ipz1_s":11,"ipz2_s":12,"itrpv4_s":13,"itrpa1_s":14,
    "itrpc1_s":18,"itrpc3_s":19,"itrpc6_s":20,"Ts":21,
}

BLUE  = "#2176AE"
RED   = "#C1121F"
PURP  = "#7B2D8B"
GREEN = "#3BB273"
ORG   = "#E07B00"

# 4 burst windows (slightly padded around active samples)
BURSTS = [(10, 17), (30, 37), (50, 57), (70, 77)]
BURST_LABELS = ["Burst 1\n(10–15 ms)", "Burst 2\n(30–35 ms)",
                "Burst 3\n(50–55 ms)", "Burst 4\n(70–75 ms)"]
BURST_COLORS = ["#2176AE", "#3BB273", "#E07B00", "#C1121F"]

# ── Load all cells ────────────────────────────────────────────────────────────
cell_dirs = sorted([
    d for d in glob.glob(os.path.join(BASE, "*.CNG"))
    if os.path.isdir(d) and os.path.isfile(os.path.join(d, "FUS_pulsed.txt"))
])
n_cells = len(cell_dirs)

t_common = np.linspace(0, 100, 2000)
interp = {}
for d in cell_dirs:
    name = os.path.basename(d)
    raw  = np.genfromtxt(os.path.join(d, "FUS_pulsed.txt"), comments="#", delimiter="\t")
    raw  = raw[raw[:, 0] <= 100]
    t    = raw[:, 0]
    interp[name] = {cn: np.interp(t_common, t, raw[:, ci]) for cn, ci in COL.items() if cn != "t"}

def mean_sem(cn):
    stack = np.array([interp[n][cn] for n in interp])
    return stack.mean(0), stack.std(0) / np.sqrt(len(stack))

def peak_per_burst(cn):
    """Returns array (n_cells x 4) of peak |value| per burst."""
    out = []
    for name in interp:
        row = []
        for b0, b1 in BURSTS:
            mask = (t_common >= b0) & (t_common <= b1)
            row.append(np.max(np.abs(interp[name][cn][mask])))
        out.append(row)
    return np.array(out)   # shape (n_cells, 4)

# ══════════════════════════════════════════════════════════════════════════════
# Figure 11 — Zoom 8–80 ms: all 4 bursts visible, mean±SEM
# ══════════════════════════════════════════════════════════════════════════════
ZOOM = (8, 80)
zmask = (t_common >= ZOOM[0]) & (t_common <= ZOOM[1])
tz = t_common[zmask]

channels_zoom = [
    ("P",         "Pressure  (Pa)",       "#555555"),
    ("ipz1_d",    "iPiezo1_d  (mA/cm²)", BLUE),
    ("itrpa1_d",  "iTRPA1_d  (mA/cm²)",  PURP),
    ("itrpv4_d",  "iTRPV4_d  (mA/cm²)",  GREEN),
    ("Ca_dend",   "Ca_dend  (mM)",        RED),
]

fig, axes = plt.subplots(len(channels_zoom), 1,
                         figsize=(13, 2.7 * len(channels_zoom)),
                         sharex=True, gridspec_kw={"hspace": 0.48})
fig.suptitle(f"Rested Microglia — FUS Burst Structure  (n={n_cells})",
             fontsize=12, fontweight="bold")

for ax, (cn, ylabel, col) in zip(axes, channels_zoom):
    # individual traces faded
    for name in interp:
        ax.plot(tz, interp[name][cn][zmask], color=col, alpha=0.08, lw=0.7, zorder=2)
    mu, se = mean_sem(cn)
    ax.fill_between(tz, (mu-se)[zmask], (mu+se)[zmask], color=col, alpha=0.28, zorder=3)
    ax.plot(tz, mu[zmask], color=col, lw=2.0, zorder=4,
            label=f"mean ± SEM  (n={n_cells})")
    # shade each burst
    for (b0, b1), bc in zip(BURSTS, BURST_COLORS):
        ax.axvspan(b0, b1, color=bc, alpha=0.15, zorder=0)
    ax.set_ylabel(ylabel, labelpad=5)
    ax.set_xlim(*ZOOM)
    ax.yaxis.set_major_locator(ticker.MaxNLocator(nbins=4, prune="both"))
    ax.tick_params(length=3)
    ax.legend(loc="upper right", fontsize=8)

# burst labels on top axis
for (b0, b1), bl, bc in zip(BURSTS, BURST_LABELS, BURST_COLORS):
    axes[0].text((b0+b1)/2, axes[0].get_ylim()[1]*1.02, bl,
                 ha="center", va="bottom", fontsize=7.5, color=bc, fontweight="semibold")

axes[-1].set_xlabel("Time (ms)", labelpad=6)
plt.savefig(os.path.join(OUT, "11_zoom_bursts.png"), dpi=150, bbox_inches="tight")
plt.close()
print("  saved: 11_zoom_bursts.png")

# ══════════════════════════════════════════════════════════════════════════════
# Figure 12 — Per-burst trend: mean±SEM peak across the 4 bursts
# ══════════════════════════════════════════════════════════════════════════════
trend_channels = [
    ("ipz1_d",   "Peak Piezo1 dendrite",   BLUE),
    ("itrpa1_d", "Peak TRPA1 dendrite",    PURP),
    ("itrpv4_d", "Peak TRPV4 dendrite",    GREEN),
    ("Ca_dend",  "Peak Ca²⁺ dendrite",     RED),
    ("ipz1_s",   "Peak Piezo1 soma",       BLUE),
    ("itrpa1_s", "Peak TRPA1 soma",        PURP),
]

n = len(trend_channels)
fig, axes = plt.subplots(2, 3, figsize=(14, 7),
                         gridspec_kw={"hspace": 0.55, "wspace": 0.38})
fig.suptitle(f"Rested Microglia — Peak response per FUS burst  (n={n_cells})",
             fontsize=12, fontweight="bold")

x = np.arange(1, 5)
for ax, (cn, title, col) in zip(axes.flat, trend_channels):
    mat = peak_per_burst(cn)          # (n_cells, 4)
    mu  = mat.mean(axis=0)
    se  = mat.std(axis=0) / np.sqrt(n_cells)
    ax.errorbar(x, mu, yerr=se, color=col, marker="o", markersize=6,
                lw=1.8, capsize=4, capthick=1.2, zorder=4)
    # individual cell dots (faded)
    for row in mat:
        ax.plot(x, row, color=col, alpha=0.12, lw=0.8, marker=".", markersize=3, zorder=2)
    ax.set_title(title, fontsize=9)
    ax.set_xticks(x)
    ax.set_xticklabels(["B1\n12ms", "B2\n32ms", "B3\n52ms", "B4\n72ms"], fontsize=8)
    ax.set_ylabel("|peak|  (mA/cm² or mM)", fontsize=8.5)
    ax.set_xlim(0.5, 4.5)
    ax.grid(axis="y", color="#e0e0e0", lw=0.7)
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)

plt.savefig(os.path.join(OUT, "12_burst_trends.png"), dpi=150, bbox_inches="tight")
plt.close()
print("  saved: 12_burst_trends.png")

print(f"\nDone — burst plots in: {OUT}")
