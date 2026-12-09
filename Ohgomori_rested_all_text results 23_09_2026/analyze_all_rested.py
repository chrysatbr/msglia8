import numpy as np
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
import os
import glob

PYTHON = r"C:\Users\xrysa\miniconda3\python.exe"

BASE_TXT = r"C:\Users\xrysa\msglia8\Ohgomori_rested_all_text results 23_09_2026"
BASE_SWC = r"C:\Users\xrysa\msglia8\ohgomori\CNG version"
OUT      = os.path.join(BASE_TXT, "plots_all")
os.makedirs(OUT, exist_ok=True)

TMAX   = 100.0
T_PULSE = (12.0, 75.0)   # FUS active window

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
    "lines.linewidth":   1.3,
    "font.family":       "sans-serif",
})

COL = {
    "t":0,"V_dend":1,"V_soma":2,"P":3,"Td":4,"Ca_dend":5,"Ca_soma":6,
    "ipz1_d":7,"ipz2_d":8,"itrpv4_d":9,"itrpa1_d":10,
    "ipz1_s":11,"ipz2_s":12,"itrpv4_s":13,"itrpa1_s":14,
    "F_seg":15,"i_mech":16,"delta_ca":17,
    "itrpc1_s":18,"itrpc3_s":19,"itrpc6_s":20,"Ts":21,
}

# ── Load simulation data ──────────────────────────────────────────────────────
cell_dirs = sorted([
    d for d in glob.glob(os.path.join(BASE_TXT, "*.CNG"))
    if os.path.isdir(d) and os.path.isfile(os.path.join(d, "FUS_pulsed.txt"))
])
print(f"Found {len(cell_dirs)} cells with results")

raw_data = {}
for d in cell_dirs:
    name = os.path.basename(d)
    raw  = np.genfromtxt(os.path.join(d, "FUS_pulsed.txt"), comments="#", delimiter="\t")
    raw_data[name] = raw[raw[:, 0] <= TMAX]

# ── Common time grid for mean±SEM ─────────────────────────────────────────────
t_common = np.linspace(0, TMAX, 2000)

interp_data = {}
for name, d in raw_data.items():
    interp_data[name] = {}
    t = d[:, 0]
    for cname, ci in COL.items():
        if cname == "t":
            continue
        interp_data[name][cname] = np.interp(t_common, t, d[:, ci])

def mean_sem(cname):
    stack = np.array([interp_data[n][cname] for n in interp_data])
    return stack.mean(axis=0), stack.std(axis=0) / np.sqrt(len(stack))

def style_ax(ax, ylabel, title=""):
    ax.set_ylabel(ylabel, labelpad=5)
    if title:
        ax.set_title(title, pad=4)
    ax.set_xlim(0, TMAX)
    ax.yaxis.set_major_locator(ticker.MaxNLocator(nbins=5, prune="both"))
    ax.tick_params(length=3)
    ax.axvspan(*T_PULSE, color="#FFF3CD", alpha=0.5, zorder=0)
    ax.axvline(T_PULSE[0], color="#BBBBBB", lw=0.7, ls="--", zorder=1)
    ax.axvline(T_PULSE[1], color="#BBBBBB", lw=0.7, ls="--", zorder=1)

def plot_mean_sem(ax, cname, color, label="", plot_individuals=True):
    mu, se = mean_sem(cname)
    if plot_individuals:
        for name in interp_data:
            ax.plot(t_common, interp_data[name][cname],
                    color=color, alpha=0.12, lw=0.7, zorder=2)
    ax.fill_between(t_common, mu - se, mu + se, color=color, alpha=0.30, zorder=3)
    ax.plot(t_common, mu, color=color, lw=2.0, zorder=4,
            label=label if label else f"mean ± SEM  (n={len(interp_data)})")

BLUE  = "#2176AE"
RED   = "#C1121F"
GREEN = "#3BB273"
PURP  = "#7B2D8B"
ORG   = "#E07B00"
TEAL  = "#0E8A8A"

# ═════════════════════════════════════════════════════════════════════════════
# Figure 01 — Voltage
# ═════════════════════════════════════════════════════════════════════════════
fig, axes = plt.subplots(2, 1, figsize=(11, 6), sharex=True,
                         gridspec_kw={"hspace": 0.45})
fig.suptitle(f"Rested Microglia — Membrane Voltage  (n={len(interp_data)})",
             fontsize=12, fontweight="bold")
for ax, cn, col, title, ylabel in zip(
        axes,
        ["V_dend", "V_soma"],
        [BLUE, RED],
        ["Dendritic voltage", "Somatic voltage"],
        ["V_dend  (mV)", "V_soma  (mV)"]):
    plot_mean_sem(ax, cn, col)
    style_ax(ax, ylabel, title)
    ax.legend(loc="upper right")
axes[-1].set_xlabel("Time (ms)")
plt.savefig(os.path.join(OUT, "01_voltage.png"), dpi=150, bbox_inches="tight")
plt.close()
print("  saved: 01_voltage.png")

# ═════════════════════════════════════════════════════════════════════════════
# Figure 02 — Calcium
# ═════════════════════════════════════════════════════════════════════════════
fig, axes = plt.subplots(2, 1, figsize=(11, 6), sharex=True,
                         gridspec_kw={"hspace": 0.45})
fig.suptitle(f"Rested Microglia — Intracellular Calcium  (n={len(interp_data)})",
             fontsize=12, fontweight="bold")
for ax, cn, col, title, ylabel in zip(
        axes,
        ["Ca_dend", "Ca_soma"],
        [BLUE, RED],
        ["Ca²⁺ dendrite", "Ca²⁺ soma"],
        ["Ca_dend  (mM)", "Ca_soma  (mM)"]):
    plot_mean_sem(ax, cn, col)
    style_ax(ax, ylabel, title)
    ax.legend(loc="upper right")
axes[-1].set_xlabel("Time (ms)")
plt.savefig(os.path.join(OUT, "02_calcium.png"), dpi=150, bbox_inches="tight")
plt.close()
print("  saved: 02_calcium.png")

# ═════════════════════════════════════════════════════════════════════════════
# Figure 03 — Piezo1 & Piezo2 (dendrite + soma)
# ═════════════════════════════════════════════════════════════════════════════
fig, axes = plt.subplots(4, 1, figsize=(11, 11), sharex=True,
                         gridspec_kw={"hspace": 0.50})
fig.suptitle(f"Rested Microglia — Piezo1 & Piezo2  (n={len(interp_data)})",
             fontsize=12, fontweight="bold")
panels = [
    ("Piezo1 — dendrite", "ipz1_d", BLUE, "iPiezo1_d  (mA/cm²)"),
    ("Piezo2 — dendrite", "ipz2_d", TEAL, "iPiezo2_d  (mA/cm²)"),
    ("Piezo1 — soma",     "ipz1_s", RED,  "iPiezo1_s  (mA/cm²)"),
    ("Piezo2 — soma",     "ipz2_s", ORG,  "iPiezo2_s  (mA/cm²)"),
]
for ax, (title, cn, col, ylabel) in zip(axes, panels):
    plot_mean_sem(ax, cn, col)
    style_ax(ax, ylabel, title)
    ax.legend(loc="upper right")
axes[-1].set_xlabel("Time (ms)")
plt.savefig(os.path.join(OUT, "03_piezo.png"), dpi=150, bbox_inches="tight")
plt.close()
print("  saved: 03_piezo.png")

# ═════════════════════════════════════════════════════════════════════════════
# Figure 04 — TRPV4 & TRPA1 (dendrite + soma)
# ═════════════════════════════════════════════════════════════════════════════
fig, axes = plt.subplots(4, 1, figsize=(11, 11), sharex=True,
                         gridspec_kw={"hspace": 0.50})
fig.suptitle(f"Rested Microglia — TRPV4 & TRPA1  (n={len(interp_data)})",
             fontsize=12, fontweight="bold")
panels = [
    ("TRPV4 — dendrite", "itrpv4_d", GREEN, "iTRPV4_d  (mA/cm²)"),
    ("TRPA1 — dendrite", "itrpa1_d", PURP,  "iTRPA1_d  (mA/cm²)"),
    ("TRPV4 — soma",     "itrpv4_s", GREEN, "iTRPV4_s  (mA/cm²)"),
    ("TRPA1 — soma",     "itrpa1_s", PURP,  "iTRPA1_s  (mA/cm²)"),
]
for ax, (title, cn, col, ylabel) in zip(axes, panels):
    plot_mean_sem(ax, cn, col)
    style_ax(ax, ylabel, title)
    ax.legend(loc="upper right")
axes[-1].set_xlabel("Time (ms)")
plt.savefig(os.path.join(OUT, "04_trpv4_trpa1.png"), dpi=150, bbox_inches="tight")
plt.close()
print("  saved: 04_trpv4_trpa1.png")

# ═════════════════════════════════════════════════════════════════════════════
# Figure 05 — TRPC3 & TRPC6 soma
# ═════════════════════════════════════════════════════════════════════════════
fig, axes = plt.subplots(2, 1, figsize=(11, 6), sharex=True,
                         gridspec_kw={"hspace": 0.45})
fig.suptitle(f"Rested Microglia — TRPC3 & TRPC6  (n={len(interp_data)})",
             fontsize=12, fontweight="bold")
for ax, cn, col, title, ylabel in zip(
        axes,
        ["itrpc3_s", "itrpc6_s"],
        [TEAL, ORG],
        ["TRPC3 soma", "TRPC6 soma"],
        ["iTRPC3_s  (mA/cm²)", "iTRPC6_s  (mA/cm²)"]):
    plot_mean_sem(ax, cn, col)
    style_ax(ax, ylabel, title)
    ax.legend(loc="upper right")
axes[-1].set_xlabel("Time (ms)")
plt.savefig(os.path.join(OUT, "05_trpc36.png"), dpi=150, bbox_inches="tight")
plt.close()
print("  saved: 05_trpc36.png")

# ═════════════════════════════════════════════════════════════════════════════
# Figure 06 — Tension & Pressure
# ═════════════════════════════════════════════════════════════════════════════
fig, axes = plt.subplots(3, 1, figsize=(11, 8), sharex=True,
                         gridspec_kw={"hspace": 0.50})
fig.suptitle(f"Rested Microglia — Tension & Pressure  (n={len(interp_data)})",
             fontsize=12, fontweight="bold")
for ax, cn, col, title, ylabel in zip(
        axes,
        ["P", "Td", "Ts"],
        ["#555555", BLUE, RED],
        ["Pressure", "Tension — dendrite", "Tension — soma"],
        ["Pressure  (Pa)", "Tension_dend  (mN/m)", "Tension_soma  (mN/m)"]):
    plot_mean_sem(ax, cn, col)
    style_ax(ax, ylabel, title)
    ax.legend(loc="upper right")
axes[-1].set_xlabel("Time (ms)")
plt.savefig(os.path.join(OUT, "06_tension.png"), dpi=150, bbox_inches="tight")
plt.close()
print("  saved: 06_tension.png")

# ═════════════════════════════════════════════════════════════════════════════
# Figure 07 — Per-cell peak current during pulse (boxplots for outlier check)
# ═════════════════════════════════════════════════════════════════════════════
pulse_mask = (t_common >= T_PULSE[0]) & (t_common <= T_PULSE[1])
channels_box = ["ipz1_d", "ipz2_d", "itrpv4_d", "itrpa1_d",
                "ipz1_s", "ipz2_s", "itrpv4_s", "itrpa1_s",
                "itrpc3_s", "itrpc6_s", "Ca_dend", "Ca_soma"]
labels_box   = ["Pz1_d","Pz2_d","V4_d","A1_d",
                "Pz1_s","Pz2_s","V4_s","A1_s",
                "C3_s","C6_s","Ca_d","Ca_s"]

peak_vals = {cn: [] for cn in channels_box}
for name in interp_data:
    for cn in channels_box:
        sig = interp_data[name][cn][pulse_mask]
        peak_vals[cn].append(np.max(np.abs(sig)))

fig, ax = plt.subplots(figsize=(14, 5))
fig.suptitle(f"Peak channel activity during FUS pulse (12–75 ms)  —  n={len(interp_data)} rested cells",
             fontsize=11, fontweight="bold")
bp = ax.boxplot([peak_vals[cn] for cn in channels_box],
                labels=labels_box, patch_artist=True,
                medianprops={"color": "black", "lw": 1.5},
                whiskerprops={"lw": 1.0}, capprops={"lw": 1.0})
colors_box = [BLUE, TEAL, GREEN, PURP, RED, ORG, GREEN, PURP,
              TEAL, ORG, BLUE, RED]
for patch, col in zip(bp["boxes"], colors_box):
    patch.set_facecolor(col); patch.set_alpha(0.55)
ax.set_ylabel("|peak|  (mA/cm² or mM)")
ax.set_xlabel("Channel")
ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
ax.grid(axis="y", color="#e0e0e0", lw=0.7)
plt.savefig(os.path.join(OUT, "07_peak_boxplot.png"), dpi=150, bbox_inches="tight")
plt.close()
print("  saved: 07_peak_boxplot.png")

# ═════════════════════════════════════════════════════════════════════════════
# Morphology parsing
# ═════════════════════════════════════════════════════════════════════════════
def parse_swc(path):
    raw = np.genfromtxt(path, comments="#")
    if raw.ndim == 1:
        raw = raw.reshape(1, -1)
    idx_map = {int(r[0]): i for i, r in enumerate(raw)}
    lengths, radii = [], []
    for r in raw:
        if int(r[1]) == 1:   # skip soma
            continue
        pid = int(r[6])
        if pid == -1 or pid not in idx_map:
            continue
        p = raw[idx_map[pid]]
        seg_len = np.sqrt((r[2]-p[2])**2 + (r[3]-p[3])**2 + (r[4]-p[4])**2)
        lengths.append(seg_len)
        radii.append(r[5])
    child_count = {int(r[0]): 0 for r in raw}
    for r in raw:
        pid = int(r[6])
        if pid != -1 and pid in child_count:
            child_count[pid] += 1
    n_tips = sum(1 for nid, cnt in child_count.items()
                 if cnt == 0 and int(raw[idx_map[nid]][1]) != 1)
    return {
        "total_length_um": float(np.sum(lengths)),
        "mean_diam_um":    float(2 * np.mean(radii)) if radii else 0.0,
        "n_tips":          n_tips,
        "n_segments":      len(lengths),
    }

morph = {}
missing_swc = []
for name in interp_data:
    swc_path = os.path.join(BASE_SWC, name + ".swc")
    if os.path.isfile(swc_path):
        morph[name] = parse_swc(swc_path)
    else:
        missing_swc.append(name)
        morph[name] = None

if missing_swc:
    print(f"  WARNING: SWC not found for {len(missing_swc)} cells: {missing_swc[:3]}...")

cells_with_morph = [n for n in interp_data if morph[n] is not None]
print(f"  Morphology parsed for {len(cells_with_morph)} cells")

# ═════════════════════════════════════════════════════════════════════════════
# Figure 08 — Morphology summary bar charts
# ═════════════════════════════════════════════════════════════════════════════
if cells_with_morph:
    sorted_cells = sorted(cells_with_morph,
                          key=lambda n: morph[n]["total_length_um"])
    short_names  = [n.split("-")[-1] for n in sorted_cells]

    fig, axes = plt.subplots(2, 2, figsize=(14, 7),
                             gridspec_kw={"hspace": 0.55, "wspace": 0.38})
    fig.suptitle("Ohgomori Rested — Morphological metrics per cell",
                 fontsize=12, fontweight="bold")

    metrics = [
        ("total_length_um", "Total process length (μm)", BLUE),
        ("mean_diam_um",    "Mean process diameter (μm)", RED),
        ("n_tips",          "Number of terminal tips",   GREEN),
        ("n_segments",      "Number of segments",        ORG),
    ]
    for ax, (key, label, col) in zip(axes.flat, metrics):
        vals = [morph[n][key] for n in sorted_cells]
        ax.bar(range(len(sorted_cells)), vals, color=col, alpha=0.7, width=0.8)
        ax.set_xticks(range(len(sorted_cells)))
        ax.set_xticklabels(short_names, rotation=90, fontsize=6.5)
        ax.set_ylabel(label, fontsize=9)
        ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
        ax.grid(axis="y", color="#e0e0e0", lw=0.7)

    plt.savefig(os.path.join(OUT, "08_morphology_bars.png"), dpi=150, bbox_inches="tight")
    plt.close()
    print("  saved: 08_morphology_bars.png")

# ═════════════════════════════════════════════════════════════════════════════
# Figure 09 — Correlation: morphology vs peak channel
# ═════════════════════════════════════════════════════════════════════════════
if cells_with_morph:
    corr_channels = [
        ("ipz1_d",   "Peak Piezo1 dendrite",   BLUE),
        ("itrpa1_d", "Peak TRPA1 dendrite",    PURP),
        ("itrpv4_d", "Peak TRPV4 dendrite",    GREEN),
        ("Ca_dend",  "Peak Ca²⁺ dendrite",     RED),
    ]
    x_key = "mean_diam_um"
    x_label = "Mean process diameter (μm)"

    fig, axes = plt.subplots(2, 2, figsize=(12, 8),
                             gridspec_kw={"hspace": 0.55, "wspace": 0.38})
    fig.suptitle(f"Rested Microglia — {x_label} vs peak channel current",
                 fontsize=11, fontweight="bold")

    for ax, (cn, title, col) in zip(axes.flat, corr_channels):
        x = np.array([morph[n][x_key] for n in cells_with_morph])
        y = np.array([
            np.max(np.abs(interp_data[n][cn][pulse_mask]))
            for n in cells_with_morph
        ])
        ax.scatter(x, y, color=col, alpha=0.7, s=40, zorder=3)
        # linear fit
        if len(x) > 2:
            m, b = np.polyfit(x, y, 1)
            xfit = np.linspace(x.min(), x.max(), 100)
            ax.plot(xfit, m*xfit + b, color=col, lw=1.2, ls="--", alpha=0.6)
            r = np.corrcoef(x, y)[0, 1]
            ax.set_title(f"{title}\n(r = {r:.2f})", fontsize=9)
        else:
            ax.set_title(title, fontsize=9)
        ax.set_xlabel(x_label, fontsize=9)
        ax.set_ylabel("|peak|  (mA/cm² or mM)", fontsize=9)
        ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
        ax.grid(color="#e0e0e0", lw=0.7)

    plt.savefig(os.path.join(OUT, "09_correlations.png"), dpi=150, bbox_inches="tight")
    plt.close()
    print("  saved: 09_correlations.png")

# ═════════════════════════════════════════════════════════════════════════════
# Figure 10 — Per-cell overview grid (key channels)
# ═════════════════════════════════════════════════════════════════════════════
overview_channels = [
    ("V_dend",    "V_dend (mV)",         BLUE),
    ("Ca_dend",   "Ca_dend (mM)",        RED),
    ("ipz1_d",    "iPiezo1_d (mA/cm²)", BLUE),
    ("itrpa1_d",  "iTRPA1_d (mA/cm²)",  PURP),
]
n_cells = len(interp_data)
n_cols  = len(overview_channels)

fig, axes = plt.subplots(n_cells, n_cols,
                         figsize=(3.5 * n_cols, 2.2 * n_cells),
                         sharex=True,
                         gridspec_kw={"hspace": 0.25, "wspace": 0.35})
fig.suptitle("Rested Microglia — Per-cell overview  (0–100 ms)",
             fontsize=12, fontweight="bold")

for row, name in enumerate(sorted(interp_data.keys())):
    short = name.replace("140208-2-control-", "").replace("140225-1-control-", "").replace("140225-2-control-", "")
    for col_idx, (cn, ylabel, col) in enumerate(overview_channels):
        ax = axes[row, col_idx]
        ax.plot(t_common, interp_data[name][cn], color=col, lw=0.9)
        ax.set_xlim(0, TMAX)
        ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
        ax.grid(color="#e0e0e0", lw=0.5)
        ax.yaxis.set_major_locator(ticker.MaxNLocator(nbins=3, prune="both"))
        ax.tick_params(labelsize=6, length=2)
        ax.axvspan(*T_PULSE, color="#FFF3CD", alpha=0.4, zorder=0)
        if row == 0:
            ax.set_title(ylabel, fontsize=8, fontweight="semibold")
        if col_idx == 0:
            ax.set_ylabel(short, fontsize=7, rotation=0, ha="right", va="center", labelpad=38)

for ax in axes[-1]:
    ax.set_xlabel("Time (ms)", fontsize=8)

plt.savefig(os.path.join(OUT, "10_per_cell_overview.png"), dpi=120, bbox_inches="tight")
plt.close()
print("  saved: 10_per_cell_overview.png")

print(f"\nDone — {len(interp_data)} cells — plots in: {OUT}")
