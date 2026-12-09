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
    "t":0,"V_dend":1,"V_soma":2,"P":3,"Td":4,"Ca_dend":5,"Ca_soma":6,
    "ipz1_d":7,"ipz2_d":8,"itrpv4_d":9,"itrpa1_d":10,
    "ipz1_s":11,"ipz2_s":12,"itrpv4_s":13,"itrpa1_s":14,
    "itrpc1_s":18,"itrpc3_s":19,"itrpc6_s":20,
}

BURSTS = [(10,17),(30,37),(50,57),(70,77)]
TMAX   = 100.0

# ── Load & interpolate ────────────────────────────────────────────────────────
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

def plot_panel(ax, cn, color, title, ylabel, alpha_ind=0.10):
    for name in interp:
        ax.plot(t_common, interp[name][cn],
                color=color, alpha=alpha_ind, lw=0.6, zorder=2)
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

# ── Receptor definitions ──────────────────────────────────────────────────────
# Each entry: (filename, title, cn_dend or None, cn_soma or None, color)
# TRPC1/3/6 are soma-only

RECEPTORS = [
    ("Piezo1",  "Piezo1",  "ipz1_d",   "ipz1_s",   "#2176AE"),
    ("Piezo2",  "Piezo2",  "ipz2_d",   "ipz2_s",   "#0E8A8A"),
    ("TRPV4",   "TRPV4",   "itrpv4_d", "itrpv4_s", "#3BB273"),
    ("TRPA1",   "TRPA1",   "itrpa1_d", "itrpa1_s", "#7B2D8B"),
    ("TRPC1",   "TRPC1",   None,       "itrpc1_s", "#E84855"),
    ("TRPC3",   "TRPC3",   None,       "itrpc3_s", "#0E8A8A"),
    ("TRPC6",   "TRPC6",   None,       "itrpc6_s", "#E07B00"),
]

for fname, rname, cn_d, cn_s, rcol in RECEPTORS:
    has_dend = cn_d is not None

    if has_dend:
        panel_list = [
            (cn_d, rcol, f"{rname} — dendrite", f"i{rname}_d  (mA/cm²)"),
            (cn_s, rcol, f"{rname} — soma",     f"i{rname}_s  (mA/cm²)"),
        ]
    else:
        panel_list = [
            (cn_s, rcol, f"{rname} — soma", f"i{rname}_s  (mA/cm²)"),
        ]

    n_panels = len(panel_list)
    fig, axes = plt.subplots(n_panels, 1,
                             figsize=(12, 2.8 * n_panels),
                             sharex=True,
                             gridspec_kw={"hspace": 0.50})
    if n_panels == 1:
        axes = [axes]

    fig.suptitle(
        f"Rested Microglia — {rname}  |  0–100 ms  (n={n_cells})",
        fontsize=13, fontweight="bold", y=1.01
    )
    fig.patch.set_facecolor("#fafafa")

    for ax, (cn, col, title, ylabel) in zip(axes, panel_list):
        plot_panel(ax, cn, col, title, ylabel)

    axes[-1].set_xlabel("Time (ms)", labelpad=6)

    outname = f"{fname}.png"
    plt.savefig(os.path.join(OUT, outname), dpi=150, bbox_inches="tight")
    plt.close()
    print(f"  saved: {outname}")

print(f"\nDone — {len(RECEPTORS)} figures in: {OUT}")
