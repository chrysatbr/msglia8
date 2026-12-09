import numpy as np
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
import os

plt.rcParams.update({
    "figure.facecolor":  "#fafafa",
    "axes.facecolor":    "#ffffff",
    "axes.spines.top":   False,
    "axes.spines.right": False,
    "axes.grid":         True,
    "grid.color":        "#e0e0e0",
    "grid.linewidth":    0.7,
    "axes.labelsize":    10,
    "axes.titlesize":    10,
    "axes.titleweight":  "semibold",
    "xtick.labelsize":   9,
    "ytick.labelsize":   9,
    "legend.fontsize":   8.5,
    "legend.framealpha": 0.88,
    "legend.edgecolor":  "#cccccc",
    "lines.linewidth":   1.4,
    "font.family":       "sans-serif",
})

BASE_R = r"C:\Users\xrysa\msglia8\Test17_09_2026\Ohgomori"
BASE_A = r"C:\Users\xrysa\msglia8\Test17_09_2026\Ohgomori\with activated biophysics"

CELLS = ["140208-2-control-100-1.CNG",
         "140208-2-control-100-6.CNG",
         "140225-2-control-15.CNG"]
LABELS = ["Cell 1 (100-1)", "Cell 2 (100-6)", "Cell 3 (15)"]

# Blue shades = rested, Red shades = activated
COLORS_R = ["#2176AE", "#5BA4CF", "#A8D1E7"]   # blue family
COLORS_A = ["#C1121F", "#E84855", "#F4A261"]   # red/orange family

OUT  = os.path.join(BASE_R, "plots_paired")
TMAX = 100.0
os.makedirs(OUT, exist_ok=True)

COL = {
    "t":0,"V_dend":1,"V_soma":2,"P":3,"Td":4,"Ca_dend":5,"Ca_soma":6,
    "ipz1_d":7,"ipz2_d":8,"itrpv4_d":9,"itrpa1_d":10,
    "ipz1_s":11,"ipz2_s":12,"itrpv4_s":13,"itrpa1_s":14,
    "F_seg":15,"i_mech":16,"delta_ca":17,
    "itrpc1_s":18,"itrpc3_s":19,"itrpc6_s":20,"Ts":21,
}

rested = {}
activated = {}
for lbl, cell in zip(LABELS, CELLS):
    r = np.genfromtxt(os.path.join(BASE_R, cell, "FUS_pulsed.txt"), comments="#", delimiter="\t")
    a = np.genfromtxt(os.path.join(BASE_A, cell, "FUS_pulsed.txt"), comments="#", delimiter="\t")
    rested[lbl]    = r[r[:,0] <= TMAX]
    activated[lbl] = a[a[:,0] <= TMAX]

def col(d, name): return d[:, COL[name]]

def style_ax(ax, ylabel, title=""):
    ax.set_ylabel(ylabel, labelpad=6)
    if title: ax.set_title(title, pad=4)
    ax.set_xlim(0, TMAX)
    ax.yaxis.set_major_locator(ticker.MaxNLocator(nbins=5, prune="both"))
    ax.tick_params(length=3)

def make_paired_fig(suptitle, outname, panels):
    """Each panel: (title, col_name, ylabel)
       Each cell plotted twice: rested (blue) + activated (red), dashed vs solid."""
    n = len(panels)
    fig, axes = plt.subplots(n, 1, figsize=(12, 2.8*n), sharex=True,
                             gridspec_kw={"hspace": 0.50})
    if n == 1: axes = [axes]
    fig.suptitle(suptitle, fontsize=12, fontweight="bold", y=1.01)
    fig.patch.set_facecolor("#fafafa")

    for ax, (title, cn, ylabel) in zip(axes, panels):
        for i, lbl in enumerate(LABELS):
            ax.plot(col(rested[lbl],    "t"), col(rested[lbl],    cn),
                    color=COLORS_R[i], lw=1.4, ls="--", label=f"{lbl} rested")
            ax.plot(col(activated[lbl], "t"), col(activated[lbl], cn),
                    color=COLORS_A[i], lw=1.4, ls="-",  label=f"{lbl} activated")
        style_ax(ax, ylabel, title)
        ax.legend(fontsize=7.5, loc="upper right", ncol=2)

    axes[-1].set_xlabel("Time (ms)", labelpad=6)
    plt.savefig(os.path.join(OUT, outname), dpi=150, bbox_inches="tight")
    plt.close()
    print(f"  saved: {outname}")

# ── Plots ─────────────────────────────────────────────────────────────────────
make_paired_fig("Ohgomori — Rested (--) vs Activated (―)  |  Voltage", "01_voltage.png", [
    ("V_dend", "V_dend", "V_dend (mV)"),
    ("V_soma", "V_soma", "V_soma (mV)"),
])

make_paired_fig("Ohgomori — Rested (--) vs Activated (―)  |  Calcium", "02_calcium.png", [
    ("Ca²⁺ dendrite", "Ca_dend", "Ca_dend (mM)"),
    ("Ca²⁺ soma",     "Ca_soma", "Ca_soma (mM)"),
])

make_paired_fig("Ohgomori — Rested (--) vs Activated (―)  |  TRPC channels", "03_trpc.png", [
    ("TRPC1 soma", "itrpc1_s", "iTRPC1_s (mA/cm²)"),
    ("TRPC3 soma", "itrpc3_s", "iTRPC3_s (mA/cm²)"),
    ("TRPC6 soma", "itrpc6_s", "iTRPC6_s (mA/cm²)"),
])

make_paired_fig("Ohgomori — Rested (--) vs Activated (―)  |  Piezo1 & Piezo2", "04_piezo.png", [
    ("Piezo1 dendrite", "ipz1_d",  "iPiezo1_d (mA/cm²)"),
    ("Piezo2 dendrite", "ipz2_d",  "iPiezo2_d (mA/cm²)"),
    ("Piezo1 soma",     "ipz1_s",  "iPiezo1_s (mA/cm²)"),
    ("Piezo2 soma",     "ipz2_s",  "iPiezo2_s (mA/cm²)"),
])

make_paired_fig("Ohgomori — Rested (--) vs Activated (―)  |  TRPV4 & TRPA1", "05_trpv4_trpa1.png", [
    ("TRPV4 dendrite", "itrpv4_d", "iTRPV4_d (mA/cm²)"),
    ("TRPA1 dendrite", "itrpa1_d", "iTRPA1_d (mA/cm²)"),
    ("TRPV4 soma",     "itrpv4_s", "iTRPV4_s (mA/cm²)"),
    ("TRPA1 soma",     "itrpa1_s", "iTRPA1_s (mA/cm²)"),
])

make_paired_fig("Ohgomori — Rested (--) vs Activated (―)  |  Tension & Pressure", "06_tension.png", [
    ("Pressure",           "P",  "Pressure (Pa)"),
    ("Tension — dendrite", "Td", "Tension_dend (mN/m)"),
    ("Tension — soma",     "Ts", "Tension_soma (mN/m)"),
])

print(f"\nDone — paired plots in: {OUT}")
