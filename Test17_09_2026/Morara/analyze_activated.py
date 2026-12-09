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

BASE  = r"C:\Users\xrysa\msglia8\Test17_09_2026\Morara"
CELLS = {
    "A11 (32-2)": os.path.join(BASE, "A11aCSF_Iba1-Z_32-2.CNG",  "FUS_pulsed.txt"),
    "A13 (4-16)": os.path.join(BASE, "A13aCSF_Iba1-Z_4-16.CNG",  "FUS_pulsed.txt"),
    "A9  (56)":   os.path.join(BASE, "A9aCSF_Iba1-Z_56.CNG",     "FUS_pulsed.txt"),
}
COLORS = ["#2176AE", "#E84855", "#3BB273"]
OUT    = os.path.join(BASE, "plots")
os.makedirs(OUT, exist_ok=True)

TMAX = 100.0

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
    mask = raw[:, 0] <= TMAX
    data[label] = raw[mask]

def col(d, name): return d[:, COL[name]]
def traces(cn): return [(lb, col(d,"t"), col(d,cn)) for lb,d in data.items()]

def style_ax(ax, ylabel, title=""):
    ax.set_ylabel(ylabel, labelpad=6)
    if title: ax.set_title(title, pad=4)
    ax.set_xlim(0, TMAX)
    ax.yaxis.set_major_locator(ticker.MaxNLocator(nbins=5, prune="both"))
    ax.tick_params(length=3)

def make_fig(suptitle, outname, panels):
    n = len(panels)
    fig, axes = plt.subplots(n, 1, figsize=(11, 2.6*n), sharex=True,
                             gridspec_kw={"hspace": 0.45})
    if n == 1: axes = [axes]
    fig.suptitle(suptitle, fontsize=12, fontweight="bold", y=1.01)
    fig.patch.set_facecolor("#fafafa")
    for ax, (title, cn, ylabel) in zip(axes, panels):
        for (lb, x, y), c in zip(traces(cn), COLORS):
            ax.plot(x, y, color=c, label=lb)
        style_ax(ax, ylabel, title)
        ax.legend(loc="upper right")
    axes[-1].set_xlabel("Time (ms)", labelpad=6)
    plt.savefig(os.path.join(OUT, outname), dpi=150, bbox_inches="tight")
    plt.close()
    print(f"  saved: {outname}")

# ── PLOT 1: Voltage ───────────────────────────────────────────────────────────
make_fig("Activated Microglia (Morara) — Membrane Voltage", "01_voltage.png", [
    ("Dendritic voltage", "V_dend", "V_dend  (mV)"),
    ("Somatic voltage",   "V_soma", "V_soma  (mV)"),
])

# ── PLOT 2: Calcium ───────────────────────────────────────────────────────────
make_fig("Activated Microglia (Morara) — Intracellular Calcium", "02_calcium.png", [
    ("Ca²⁺ dendrite", "Ca_dend", "Ca_dend  (mM)"),
    ("Ca²⁺ soma",     "Ca_soma", "Ca_soma  (mM)"),
])

# ── PLOT 3: FUS field ─────────────────────────────────────────────────────────
make_fig("Activated Microglia (Morara) — FUS Field", "03_fus_field.png", [
    ("Pressure",           "P",  "Pressure  (Pa)"),
    ("Tension — dendrite", "Td", "Tension_dend  (mN/m)"),
    ("Tension — soma",     "Ts", "Tension_soma  (mN/m)"),
])

# ── PLOT 4: Piezo ─────────────────────────────────────────────────────────────
make_fig("Activated Microglia (Morara) — Piezo1 & Piezo2", "04_piezo.png", [
    ("Piezo1 — dendrite", "ipz1_d", "iPiezo1_d  (mA/cm²)"),
    ("Piezo2 — dendrite", "ipz2_d", "iPiezo2_d  (mA/cm²)"),
    ("Piezo1 — soma",     "ipz1_s", "iPiezo1_s  (mA/cm²)"),
    ("Piezo2 — soma",     "ipz2_s", "iPiezo2_s  (mA/cm²)"),
])

# ── PLOT 5: TRPV4 + TRPA1 ────────────────────────────────────────────────────
make_fig("Activated Microglia (Morara) — TRPV4 & TRPA1", "05_trpv4_trpa1.png", [
    ("TRPV4 — dendrite", "itrpv4_d", "iTRPV4_d  (mA/cm²)"),
    ("TRPA1 — dendrite", "itrpa1_d", "iTRPA1_d  (mA/cm²)"),
    ("TRPV4 — soma",     "itrpv4_s", "iTRPV4_s  (mA/cm²)"),
    ("TRPA1 — soma",     "itrpa1_s", "iTRPA1_s  (mA/cm²)"),
])

# ── PLOT 6: TRPC soma ─────────────────────────────────────────────────────────
make_fig("Activated Microglia (Morara) — TRPC Channels (soma)", "06_trpc.png", [
    ("TRPC1 soma", "itrpc1_s", "iTRPC1_s  (mA/cm²)"),
    ("TRPC3 soma", "itrpc3_s", "iTRPC3_s  (mA/cm²)"),
    ("TRPC6 soma", "itrpc6_s", "iTRPC6_s  (mA/cm²)"),
])

# ── PLOT 7: Overview 3×4 ─────────────────────────────────────────────────────
OVERVIEW = [
    ("Voltage (V_dend)", "V_dend",   "mV"),
    ("Ca²⁺ dendrite",   "Ca_dend",  "mM"),
    ("TRPC3 soma",      "itrpc3_s", "mA/cm²"),
    ("TRPA1 dendrite",  "itrpa1_d", "mA/cm²"),
]
fig, axes = plt.subplots(3, 4, figsize=(16, 9), sharex=True,
                         gridspec_kw={"hspace": 0.55, "wspace": 0.38})
fig.suptitle("Activated Microglia (Morara) — Overview per Cell  (0–100 ms)",
             fontsize=12, fontweight="bold")
fig.patch.set_facecolor("#fafafa")
for row, (lb, d) in enumerate(data.items()):
    t = col(d, "t")
    for c, (ptitle, cname, ylabel) in enumerate(OVERVIEW):
        ax = axes[row, c]
        ax.plot(t, col(d, cname), color=COLORS[row], lw=1.3)
        ax.set_xlim(0, TMAX)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.grid(color="#e0e0e0", lw=0.7)
        ax.yaxis.set_major_locator(ticker.MaxNLocator(nbins=4, prune="both"))
        ax.tick_params(labelsize=8, length=3)
        if row == 0: ax.set_title(ptitle, fontsize=9, fontweight="semibold")
        if c == 0:   ax.set_ylabel(f"{lb}\n({ylabel})", fontsize=8.5)
for ax in axes[-1]:
    ax.set_xlabel("Time (ms)", fontsize=9)
plt.savefig(os.path.join(OUT, "07_overview.png"), dpi=150, bbox_inches="tight")
plt.close()
print("  saved: 07_overview.png")

print(f"\nDone — plots in: {OUT}")
