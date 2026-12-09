"""
Volume Fraction Analysis
========================
Compares base SWC morphology vs cell with nano processes.
Data columns: L, V_Ratio, Volume, Surface, Surface/Volume
"""

import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import numpy as np

# ── Parse helpers ─────────────────────────────────────────────────────────────

def parse_single_block(lines):
    """Parse one table block (header line + data lines) → dict of lists."""
    data = {k: [] for k in ["L", "V_Ratio", "Volume", "Surface", "SV"]}
    for line in lines:
        line = line.strip()
        if not line or line.startswith("L"):
            continue
        parts = line.split()
        if len(parts) >= 5:
            try:
                data["L"].append(float(parts[0]))
                data["V_Ratio"].append(float(parts[1]))
                data["Volume"].append(float(parts[2]))
                data["Surface"].append(float(parts[3]))
                data["SV"].append(float(parts[4]))
            except ValueError:
                pass
    return {k: np.array(v) for k, v in data.items()}


def parse_file(path):
    """Parse a file that may contain one or multiple table blocks."""
    with open(path, encoding="utf-8") as f:
        raw = f.readlines()

    blocks = []
    current = []
    for line in raw:
        stripped = line.strip()
        if stripped.startswith("L\t") or stripped.startswith("L "):
            if current:
                blocks.append(parse_single_block(current))
            current = [line]
        else:
            current.append(line)
    if current:
        blocks.append(parse_single_block(current))

    # Drop empty blocks
    blocks = [b for b in blocks if len(b["L"]) > 0]
    return blocks


# ── Load data ─────────────────────────────────────────────────────────────────

base_blocks = parse_file(r"C:\Users\xrysa\msglia8\Text results\VolumFraction.txt")
nano_blocks = parse_file(r"C:\Users\xrysa\msglia8\Text results\VolumFraction_nano.txt")

base = base_blocks[0]  # single block

# Labels for nano datasets
nano_labels = [f"Nano set {i+1}" for i in range(len(nano_blocks))]

# Colour palette
BASE_COLOR  = "#333333"
NANO_COLORS = ["#D62728", "#1F77B4", "#2CA02C", "#FF7F0E"]

# ── Figure layout ─────────────────────────────────────────────────────────────

metrics = [
    ("V_Ratio",  "Volume Fraction (V_Ratio)",           True),
    ("Volume",   "Cumulative Volume (µm³)",              False),
    ("Surface",  "Cumulative Surface Area (µm²)",        False),
    ("SV",       "Surface / Volume Ratio (µm⁻¹)",       False),
]

fig, axes = plt.subplots(2, 2, figsize=(13, 9))
fig.suptitle("Microglia: Base SWC vs Nano Processes\nVolume Fraction Analysis",
             fontsize=14, fontweight="bold", y=1.01)
axes = axes.flatten()

for ax, (key, ylabel, log_y) in zip(axes, metrics):
    # Base SWC
    ax.plot(base["L"], base[key],
            color=BASE_COLOR, lw=2.2, marker="o", ms=5, zorder=5,
            label="Base SWC")

    # Nano datasets
    for nb, label, color in zip(nano_blocks, nano_labels, NANO_COLORS):
        ax.plot(nb["L"], nb[key],
                color=color, lw=1.8, marker="s", ms=4,
                label=label, alpha=0.85)

    ax.set_xlabel("L (µm)", fontsize=11)
    ax.set_ylabel(ylabel, fontsize=11)
    ax.set_title(ylabel, fontsize=11, pad=6)
    if log_y:
        ax.set_yscale("log")
    ax.legend(fontsize=9, framealpha=0.8)
    ax.grid(True, alpha=0.3, linestyle="--")
    ax.tick_params(labelsize=9)

plt.tight_layout()
out_path = r"C:\Users\xrysa\msglia8\Text results\VolumFraction_comparison.png"
plt.savefig(out_path, dpi=150, bbox_inches="tight")
print(f"Saved: {out_path}")
plt.show()


# ── Bonus: ratio plot (nano / base) ──────────────────────────────────────────

fig2, axes2 = plt.subplots(1, 3, figsize=(14, 4.5))
fig2.suptitle("Nano / Base Ratio  (how much nano processes add)",
              fontsize=13, fontweight="bold")

ratio_metrics = [
    ("Volume",  "Volume ratio (Nano / Base)"),
    ("Surface", "Surface ratio (Nano / Base)"),
    ("SV",      "Surface/Volume ratio (Nano / Base)"),
]

for ax, (key, title) in zip(axes2, ratio_metrics):
    for nb, label, color in zip(nano_blocks, nano_labels, NANO_COLORS):
        # Interpolate base onto nano L grid for fair comparison
        base_interp = np.interp(nb["L"], base["L"], base[key])
        ratio = nb[key] / np.where(base_interp == 0, np.nan, base_interp)
        ax.plot(nb["L"], ratio, color=color, lw=2, marker="s", ms=4, label=label)

    ax.axhline(1.0, color="black", lw=1.2, linestyle="--", label="Baseline (=1)")
    ax.set_xlabel("L (µm)", fontsize=11)
    ax.set_ylabel("Ratio", fontsize=11)
    ax.set_title(title, fontsize=10)
    ax.legend(fontsize=9)
    ax.grid(True, alpha=0.3, linestyle="--")
    ax.tick_params(labelsize=9)

plt.tight_layout()
out_path2 = r"C:\Users\xrysa\msglia8\Text results\VolumFraction_ratios.png"
plt.savefig(out_path2, dpi=150, bbox_inches="tight")
print(f"Saved: {out_path2}")
plt.show()

# ── Print summary table ───────────────────────────────────────────────────────

print("\n=== Summary at maximum L ===")
print(f"{'Dataset':<14} {'V_Ratio':>10} {'Volume':>10} {'Surface':>10} {'S/V':>10}")
print("-" * 56)

def last(arr): return arr[-1] if len(arr) else float("nan")

print(f"{'Base SWC':<14} {last(base['V_Ratio']):>10.5f} {last(base['Volume']):>10.1f} "
      f"{last(base['Surface']):>10.1f} {last(base['SV']):>10.3f}")
for nb, label in zip(nano_blocks, nano_labels):
    print(f"{label:<14} {last(nb['V_Ratio']):>10.5f} {last(nb['Volume']):>10.1f} "
          f"{last(nb['Surface']):>10.1f} {last(nb['SV']):>10.3f}")
