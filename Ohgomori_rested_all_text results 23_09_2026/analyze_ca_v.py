import numpy as np
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
import os, glob

BASE = r"C:\Users\xrysa\msglia8\Ohgomori_rested_all_text results 23_09_2026"
OUT  = os.path.join(BASE, "plots_per_receptor")
os.makedirs(OUT, exist_ok=True)

plt.rcParams.update({
    "figure.facecolor": "#fafafa", "axes.facecolor": "#ffffff",
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.color": "#e0e0e0", "grid.linewidth": 0.7,
    "axes.labelsize": 10, "axes.titlesize": 10, "axes.titleweight": "semibold",
    "xtick.labelsize": 9, "ytick.labelsize": 9,
    "legend.fontsize": 8.5, "lines.linewidth": 1.5, "font.family": "sans-serif",
})

COL = {
    "t":0,"V_dend":1,"V_soma":2,"Ca_dend":5,"Ca_soma":6,
}

BURSTS = [(10,17),(30,37),(50,57),(70,77)]
TMAX   = 100.0

cell_dirs = sorted([
    d for d in glob.glob(os.path.join(BASE, "*.CNG"))
    if os.path.isdir(d) and os.path.isfile(os.path.join(d, "FUS_pulsed.txt"))
])
n_cells = len(cell_dirs)
print(f"Loading {n_cells} cells...")

t_common = np.linspace(0, TMAX, 5000)
interp = {}
for d in cell_dirs:
    name = os.path.basename(d)
    raw  = np.genfromtxt(os.path.join(d, "FUS_pulsed.txt"), comments="#", delimiter="\t")
    raw  = raw[raw[:, 0] <= TMAX]
    t    = raw[:, 0]
    interp[name] = {cn: np.interp(t_common, t, raw[:, ci])
                    for cn, ci in COL.items() if cn != "t"}

def mean_sem(cn):
    stack = np.array([interp[n][cn] for n in interp])
    return stack.mean(0), stack.std(0) / np.sqrt(len(stack))

def shade_bursts(ax):
    for b0, b1 in BURSTS:
        ax.axvspan(b0, b1, color="#FFE082", alpha=0.45, zorder=0)
        ax.axvline(b0, color="#BBBBBB", lw=0.6, ls="--", zorder=1)
        ax.axvline(b1, color="#BBBBBB", lw=0.6, ls="--", zorder=1)

def plot_panel(ax, cn, color, title, ylabel):
    for name in interp:
        ax.plot(t_common, interp[name][cn],
                color=color, alpha=0.10, lw=0.6, zorder=2)
    mu, se = mean_sem(cn)
    ax.fill_between(t_common, mu-se, mu+se, color=color, alpha=0.30, zorder=3)
    ax.plot(t_common, mu, color=color, lw=2.0, zorder=4,
            label=f"mean ± SEM  (n={n_cells})")
    shade_bursts(ax)
    ax.set_title(title, pad=4)
    ax.set_ylabel(ylabel, labelpad=5)
    ax.set_xlim(0, TMAX)
    ax.yaxis.set_major_locator(ticker.MaxNLocator(nbins=4, prune="both"))
    ax.tick_params(length=3)
    ax.legend(loc="upper right", fontsize=8)

# ── Figure: Ca²⁺ ─────────────────────────────────────────────────────────────
fig, axes = plt.subplots(2, 1, figsize=(12, 6), sharex=True,
                         gridspec_kw={"hspace": 0.50})
fig.suptitle(f"Rested Microglia — Ca²⁺  |  0–100 ms  (n={n_cells})",
             fontsize=13, fontweight="bold", y=1.01)
fig.patch.set_facecolor("#fafafa")

plot_panel(axes[0], "Ca_dend", "#C1121F", "Ca²⁺ — dendrite", "Ca_dend  (mM)")
plot_panel(axes[1], "Ca_soma", "#C1121F", "Ca²⁺ — soma",     "Ca_soma  (mM)")
axes[-1].set_xlabel("Time (ms)", labelpad=6)

plt.savefig(os.path.join(OUT, "Ca.png"), dpi=150, bbox_inches="tight")
plt.close()
print("  saved: Ca.png")

# ── Figure: Voltage ───────────────────────────────────────────────────────────
fig, axes = plt.subplots(2, 1, figsize=(12, 6), sharex=True,
                         gridspec_kw={"hspace": 0.50})
fig.suptitle(f"Rested Microglia — Membrane Voltage  |  0–100 ms  (n={n_cells})",
             fontsize=13, fontweight="bold", y=1.01)
fig.patch.set_facecolor("#fafafa")

plot_panel(axes[0], "V_dend", "#2176AE", "Voltage — dendrite", "V_dend  (mV)")
plot_panel(axes[1], "V_soma", "#2176AE", "Voltage — soma",     "V_soma  (mV)")
axes[-1].set_xlabel("Time (ms)", labelpad=6)

plt.savefig(os.path.join(OUT, "Voltage.png"), dpi=150, bbox_inches="tight")
plt.close()
print("  saved: Voltage.png")

print(f"\nDone — Ca.png + Voltage.png in: {OUT}")
