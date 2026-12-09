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
    "lines.linewidth":   1.5,
    "font.family":       "sans-serif",
})

BASE = r"C:\Users\xrysa\msglia8\Test17_09_2026\Ohgomori"
CELLS = {
    "Cell 1 (100-1)": os.path.join(BASE, "140208-2-control-100-1.CNG", "FUS_pulsed.txt"),
    "Cell 2 (100-6)": os.path.join(BASE, "140208-2-control-100-6.CNG", "FUS_pulsed.txt"),
    "Cell 3 (15)":    os.path.join(BASE, "140225-2-control-15.CNG",    "FUS_pulsed.txt"),
}
COLORS = ["#2176AE", "#E84855", "#3BB273"]
OUT    = os.path.join(BASE, "plots")
os.makedirs(OUT, exist_ok=True)

T1, T2 = 8.0, 82.0   # zoom window around pulse (12–75 ms)

COL = {
    "t":0,"V_dend":1,"V_soma":2,"P":3,"Td":4,"Ca_dend":5,"Ca_soma":6,
    "ipz1_d":7,"ipz2_d":8,"itrpv4_d":9,"itrpa1_d":10,
    "ipz1_s":11,"ipz2_s":12,"itrpv4_s":13,"itrpa1_s":14,
    "F_seg":15,"i_mech":16,"delta_ca":17,
    "itrpc1_s":18,"itrpc3_s":19,"itrpc6_s":20,"Ts":21,
}

data = {}
for label, path in CELLS.items():
    raw  = np.genfromtxt(path, comments="#", delimiter="\t")
    mask = (raw[:,0] >= T1) & (raw[:,0] <= T2)
    data[label] = raw[mask]

def col(d, name): return d[:, COL[name]]
def traces(cn): return [(lb, col(d,"t"), col(d,cn)) for lb,d in data.items()]

def style_ax(ax, ylabel, title=""):
    ax.set_ylabel(ylabel, labelpad=6)
    if title: ax.set_title(title, pad=4)
    ax.set_xlim(T1, T2)
    ax.yaxis.set_major_locator(ticker.MaxNLocator(nbins=5, prune="both"))
    ax.tick_params(length=3)
    # shade the FUS pulse window
    ax.axvspan(12, 75, color="#FFF3CD", alpha=0.55, zorder=0, label="_pulse")
    ax.axvline(12, color="#AAAAAA", lw=0.8, ls="--", zorder=1)
    ax.axvline(75, color="#AAAAAA", lw=0.8, ls="--", zorder=1)

# ── Figure 1: Voltage + Tension during pulse ─────────────────────────────────
fig, axes = plt.subplots(4, 1, figsize=(11, 11), sharex=True,
                         gridspec_kw={"hspace": 0.50})
fig.suptitle("FUS Pulse Window  (8 – 82 ms)  —  Rested Microglia",
             fontsize=12, fontweight="bold")
fig.patch.set_facecolor("#fafafa")

panels_v = [
    ("Pressure",          traces("P"),    "Pressure  (Pa)"),
    ("Dendritic voltage", traces("V_dend"),"V_dend  (mV)"),
    ("Tension — dendrite",traces("Td"),   "Tension_dend  (mN/m)"),
    ("Ca²⁺ dendrite",     traces("Ca_dend"),"Ca_dend  (mM)"),
]
for ax, (title, tr, ylabel) in zip(axes, panels_v):
    for (lb, x, y), c in zip(tr, COLORS):
        ax.plot(x, y, color=c, label=lb)
    style_ax(ax, ylabel, title)
    ax.legend(loc="upper right")

axes[-1].set_xlabel("Time (ms)", labelpad=6)
plt.savefig(os.path.join(OUT, "08_zoom_voltage_tension.png"), dpi=150, bbox_inches="tight")
plt.close()
print("  saved: 08_zoom_voltage_tension.png")

# ── Figure 2: Mechanosensitive channels — DENDRITE ───────────────────────────
fig, axes = plt.subplots(4, 1, figsize=(11, 11), sharex=True,
                         gridspec_kw={"hspace": 0.50})
fig.suptitle("FUS Pulse Window  —  Mechanosensitive Channels (dendrite)",
             fontsize=12, fontweight="bold")
fig.patch.set_facecolor("#fafafa")

panels_d = [
    ("Piezo1 — dendrite", traces("ipz1_d"),   "iPiezo1_d  (mA/cm²)"),
    ("Piezo2 — dendrite", traces("ipz2_d"),   "iPiezo2_d  (mA/cm²)"),
    ("TRPV4  — dendrite", traces("itrpv4_d"), "iTRPV4_d  (mA/cm²)"),
    ("TRPA1  — dendrite", traces("itrpa1_d"), "iTRPA1_d  (mA/cm²)"),
]
for ax, (title, tr, ylabel) in zip(axes, panels_d):
    for (lb, x, y), c in zip(tr, COLORS):
        ax.plot(x, y, color=c, label=lb)
    style_ax(ax, ylabel, title)
    ax.legend(loc="upper right")

axes[-1].set_xlabel("Time (ms)", labelpad=6)
plt.savefig(os.path.join(OUT, "09_zoom_mech_dendrite.png"), dpi=150, bbox_inches="tight")
plt.close()
print("  saved: 09_zoom_mech_dendrite.png")

# ── Figure 3: Mechanosensitive channels — SOMA ───────────────────────────────
fig, axes = plt.subplots(4, 1, figsize=(11, 11), sharex=True,
                         gridspec_kw={"hspace": 0.50})
fig.suptitle("FUS Pulse Window  —  Mechanosensitive Channels (soma)",
             fontsize=12, fontweight="bold")
fig.patch.set_facecolor("#fafafa")

panels_s = [
    ("Piezo1 — soma", traces("ipz1_s"),   "iPiezo1_s  (mA/cm²)"),
    ("Piezo2 — soma", traces("ipz2_s"),   "iPiezo2_s  (mA/cm²)"),
    ("TRPV4  — soma", traces("itrpv4_s"), "iTRPV4_s  (mA/cm²)"),
    ("TRPA1  — soma", traces("itrpa1_s"), "iTRPA1_s  (mA/cm²)"),
]
for ax, (title, tr, ylabel) in zip(axes, panels_s):
    for (lb, x, y), c in zip(tr, COLORS):
        ax.plot(x, y, color=c, label=lb)
    style_ax(ax, ylabel, title)
    ax.legend(loc="upper right")

axes[-1].set_xlabel("Time (ms)", labelpad=6)
plt.savefig(os.path.join(OUT, "10_zoom_mech_soma.png"), dpi=150, bbox_inches="tight")
plt.close()
print("  saved: 10_zoom_mech_soma.png")

# ── Figure 4: TRPC soma during pulse ─────────────────────────────────────────
fig, axes = plt.subplots(3, 1, figsize=(11, 8), sharex=True,
                         gridspec_kw={"hspace": 0.50})
fig.suptitle("FUS Pulse Window  —  TRPC Channels (soma)",
             fontsize=12, fontweight="bold")
fig.patch.set_facecolor("#fafafa")

for ax, (title, cn, ylabel) in zip(axes, [
    ("TRPC1 soma", "itrpc1_s", "iTRPC1_s  (mA/cm²)"),
    ("TRPC3 soma", "itrpc3_s", "iTRPC3_s  (mA/cm²)"),
    ("TRPC6 soma", "itrpc6_s", "iTRPC6_s  (mA/cm²)"),
]):
    for (lb, x, y), c in zip(traces(cn), COLORS):
        ax.plot(x, y, color=c, label=lb)
    style_ax(ax, ylabel, title)
    ax.legend(loc="upper right")

axes[-1].set_xlabel("Time (ms)", labelpad=6)
plt.savefig(os.path.join(OUT, "11_zoom_trpc.png"), dpi=150, bbox_inches="tight")
plt.close()
print("  saved: 11_zoom_trpc.png")

print(f"\nDone — zoom plots in: {OUT}")
