#!/usr/bin/env python3
"""
FUS Rested vs Activated — Publication Comparison Figure
=========================================================
Self-contained script. Run directly:
    python FUS_comparison_figure.py

Produces:  FUS_comparison_figure.png  (300 dpi)
           FUS_comparison_figure.pdf  (vector, for journal submission)

Layout — 3 rows × 3 columns:
  Row 1 (A–C):  Mean ± SEM traces for Single Pulse / Pulsed / Continuous
                Top panel: V_dend  |  Bottom panel: Ca_dend
  Row 2 (D–E):  Bar + scatter: Peak [Ca²⁺]  |  ΔV  (all 3 protocols)
  Row 3 (F):    Channel peak currents — Rested vs Activated (pulsed)
"""

import os, sys
import numpy as np
import matplotlib
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import matplotlib.patches as mpatches
from matplotlib.ticker import MaxNLocator, AutoMinorLocator

# ═══════════════════════════════════════════════════════════════
#  USER DATA PATHS  (copied from FUS_analysis.py)
# ═══════════════════════════════════════════════════════════════

CA_UNIT  = "uM"
CA_SCALE = 1e3        # mM → µM

CELL_FILES = {
    # ── Rested Microglia ──
    "Rested 100-1": {
        "single_pulse": r"C:\Users\xrysa\msglia5\Baseline FUS results\Ohgmori\140208-2-control-100-1\Single FUS\FUS_single_pulse.txt",
        "pulsed":       r"C:\Users\xrysa\msglia5\Baseline FUS results\Ohgmori\140208-2-control-100-1\Pulse\FUS_pulsed.txt",
        "continuous":   r"C:\Users\xrysa\msglia5\Baseline FUS results\Ohgmori\140208-2-control-100-1\Continous\FUS_continuous.txt",
    },
    "Rested 100-6": {
        "single_pulse": r"C:\Users\xrysa\msglia5\Baseline FUS results\Ohgmori\140208-2-control-100-6\Single\FUS_single_pulse.txt",
        "pulsed":       r"C:\Users\xrysa\msglia5\Baseline FUS results\Ohgmori\140208-2-control-100-6\Pulse\FUS_pulsed.txt",
        "continuous":   r"C:\Users\xrysa\msglia5\Baseline FUS results\Ohgmori\140208-2-control-100-6\Continous\FUS_continuous.txt",
    },
    "Rested 15": {
        "single_pulse": r"C:\Users\xrysa\msglia5\Baseline FUS results\Ohgmori\140225-2-control-15\Single\FUS_single_pulse.txt",
        "pulsed":       r"C:\Users\xrysa\msglia5\Baseline FUS results\Ohgmori\140225-2-control-15\Pulse\FUS_pulsed.txt",
        "continuous":   r"C:\Users\xrysa\msglia5\Baseline FUS results\Ohgmori\140225-2-control-15\Continous\FUS_continuous.txt",
    },
    # ── Activated Microglia (Tsirka) ──
    "Activated m23": {
        "single_pulse": r"C:\Users\xrysa\msglia5\Baseline FUS results\Tsirka\m23_CELL1\Single FUS\FUS_single_pulse.txt",
        "pulsed":       r"C:\Users\xrysa\msglia5\Baseline FUS results\Tsirka\m23_CELL1\Pulse\FUS_pulsed.txt",
        "continuous":   r"C:\Users\xrysa\msglia5\Baseline FUS results\Tsirka\m23_CELL1\Continous\FUS_continuous.txt",
    },
    "Activated m30": {
        "single_pulse": r"C:\Users\xrysa\msglia5\Baseline FUS results\Tsirka\m30_CELL1\Single FUS\FUS_single_pulse.txt",
        "pulsed":       r"C:\Users\xrysa\msglia5\Baseline FUS results\Tsirka\m30_CELL1\Pulse\FUS_pulsed.txt",
        "continuous":   r"C:\Users\xrysa\msglia5\Baseline FUS results\Tsirka\m30_CELL1\Continous\FUS_continuous.txt",
    },
    "Activated m32": {
        "single_pulse": r"C:\Users\xrysa\msglia5\Baseline FUS results\Tsirka\m32_CELL5\Single FUS\FUS_single_pulse.txt",
        "pulsed":       r"C:\Users\xrysa\msglia5\Baseline FUS results\Tsirka\m32_CELL5\Pulse\FUS_pulsed.txt",
        "continuous":   r"C:\Users\xrysa\msglia5\Baseline FUS results\Tsirka\m32_CELL5\Continous\FUS_continuous.txt",
    },
    # ── Activated Microglia (Morara) ──
    "Activated A9a": {
        "single_pulse": r"C:\Users\xrysa\msglia5\Baseline FUS results\Morara\A9aCSF_Iba1-Z_56\Single FUS\FUS_single_pulse.txt",
        "pulsed":       r"C:\Users\xrysa\msglia5\Baseline FUS results\Morara\A9aCSF_Iba1-Z_56\Pulse\FUS_pulsed.txt",
        "continuous":   r"C:\Users\xrysa\msglia5\Baseline FUS results\Morara\A9aCSF_Iba1-Z_56\Continous\FUS_continuous.txt",
    },
    "Activated A11a": {
        "single_pulse": r"C:\Users\xrysa\msglia5\Baseline FUS results\Morara\A11aCSF_Iba1-Z_32-2\Single FUS\FUS_single_pulse.txt",
        "pulsed":       r"C:\Users\xrysa\msglia5\Baseline FUS results\Morara\A11aCSF_Iba1-Z_32-2\Pulse\FUS_pulsed.txt",
        "continuous":   r"C:\Users\xrysa\msglia5\Baseline FUS results\Morara\A11aCSF_Iba1-Z_32-2\Continous\FUS_continuous.txt",
    },
    "Activated A13a": {
        "single_pulse": r"C:\Users\xrysa\msglia5\Baseline FUS results\Morara\A13aCSF_Iba1-Z_4-16\Single FUS\FUS_single_pulse.txt",
        "pulsed":       r"C:\Users\xrysa\msglia5\Baseline FUS results\Morara\A13aCSF_Iba1-Z_4-16\Pulse\FUS_pulsed.txt",
        "continuous":   r"C:\Users\xrysa\msglia5\Baseline FUS results\Morara\A13aCSF_Iba1-Z_4-16\Continous\FUS_continuous.txt",
    },
}

GROUPS = {
    "Rested":    ["Rested 100-1", "Rested 100-6", "Rested 15"],
    "Activated": ["Activated m23","Activated m30","Activated m32",
                  "Activated A9a","Activated A11a","Activated A13a"],
}

OUTPUT_FILE = "FUS_comparison_figure"

# ═══════════════════════════════════════════════════════════════
#  COLUMN MAPS  (same as original)
# ═══════════════════════════════════════════════════════════════

COLS_18 = ['t','V_dend','V_soma','P','Tension','Ca_dend','Ca_soma',
           'ipiezo1_d','ipiezo2_d','itrpv4_d','itrpa1_d',
           'ipiezo1_s','ipiezo2_s','itrpv4_s','itrpa1_s',
           'F_seg','i_mech','delta_ca']
COLS_14 = ['t','V_dend','V_soma','P','Tension','Ca_dend','Ca_soma',
           'ipiezo1','ipiezo2','itrpv4','itrpa1','F_seg','i_mech','delta_ca']
COLS_13 = ['t','V_dend','P','Tension','Ca_dend','Ca_soma',
           'ipiezo1','ipiezo2','itrpv4','itrpa1','F_seg','i_mech','delta_ca']
COLS_8  = ['t','V_dend','P','Tension','Ca_dend','Ca_soma','ipiezo1','ipiezo2']
COLS_7  = ['t','V_dend','P','Tension','Ca_dend','F_seg','dT']
COLS_6  = ['t','V_dend','P','Tension','Ca_dend','F_seg']

def parse_file(path):
    if path is None or not os.path.exists(path):
        return None
    rows = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            try:
                rows.append([float(x) for x in line.split()])
            except ValueError:
                continue
    if not rows:
        return None
    arr = np.array(rows)
    nc  = arr.shape[1]
    if   nc >= 18: names = COLS_18
    elif nc >= 14: names = COLS_14
    elif nc >= 13: names = COLS_13
    elif nc >= 8:  names = COLS_8
    elif nc >= 7:  names = COLS_7
    else:          names = COLS_6
    return {n: arr[:, i] for i, n in enumerate(names[:nc])}


def analyze(d):
    if d is None:
        return None
    t, Ca, P, V = d['t'], d['Ca_dend'], d['P'], d['V_dend']
    s    = CA_SCALE
    bl   = (t >= 3) & (t < 10)
    if bl.sum() == 0:
        bl = slice(0, min(5, len(t)))
    ca_bl = np.mean(Ca[bl])
    v_bl  = np.mean(V[bl])
    ca_pk = np.max(Ca)
    v_pk  = np.max(V)
    return dict(ca_bl=ca_bl, ca_pk=ca_pk, v_bl=v_bl, v_pk=v_pk,
                dv=v_pk - v_bl, P=P, t=t)


# ═══════════════════════════════════════════════════════════════
#  NATURE STYLE
# ═══════════════════════════════════════════════════════════════

COL_R    = "#2166AC"    # Rested   — steel blue
COL_A    = "#D6604D"    # Activated — terracotta
COL_R_L  = "#9ECAE1"
COL_A_L  = "#FDBF93"

CH_COLORS = {"ipiezo1": "#D62728", "ipiezo2": "#FF7F0E",
             "itrpv4":  "#2CA02C", "itrpa1":  "#1F77B4"}
CH_LABELS = {"ipiezo1": "Piezo1",  "ipiezo2": "Piezo2",
             "itrpv4":  "TRPV4",   "itrpa1":  "TRPA1"}

PROTO_LABEL = {"single_pulse": "Single Pulse",
               "pulsed":       "Pulsed",
               "continuous":   "Continuous"}
PROTO_SHORT = {"single_pulse": "Single\nPulse",
               "pulsed":       "Pulsed",
               "continuous":   "Cont."}

def set_style():
    matplotlib.rcParams.update({
        "font.family":        "sans-serif",
        "font.sans-serif":    ["Helvetica Neue","Helvetica","Arial","DejaVu Sans"],
        "font.size":          9,
        "axes.linewidth":     0.8,
        "axes.labelsize":     9,
        "axes.titlesize":     10,
        "axes.titleweight":   "bold",
        "axes.titlepad":      5,
        "axes.labelpad":      4,
        "axes.spines.top":    False,
        "axes.spines.right":  False,
        "xtick.major.width":  0.7,  "ytick.major.width":  0.7,
        "xtick.minor.width":  0.5,  "ytick.minor.width":  0.5,
        "xtick.major.size":   3.5,  "ytick.major.size":   3.5,
        "xtick.minor.size":   2.0,  "ytick.minor.size":   2.0,
        "xtick.labelsize":    8.5,  "ytick.labelsize":    8.5,
        "xtick.direction":    "out","ytick.direction":    "out",
        "lines.linewidth":    1.4,
        "lines.solid_capstyle": "round",
        "legend.fontsize":    8,    "legend.frameon":     False,
        "legend.handlelength":1.6,  "legend.handletextpad":0.5,
        "figure.facecolor":   "white",
        "axes.facecolor":     "white",
        "savefig.dpi":        300,
        "savefig.bbox":       "tight",
        "savefig.pad_inches": 0.05,
                    })


def shade_fus(ax, P, t, alpha=1.0):
    on = False
    for i in range(len(t)):
        if P[i] > 0 and not on:
            on, t0 = True, t[i]
        elif P[i] == 0 and on:
            on = False
            ax.axvspan(t0, t[i-1], color="#F0F0F0", alpha=alpha, lw=0, zorder=0)
    if on:
        ax.axvspan(t0, t[-1], color="#F0F0F0", alpha=alpha, lw=0, zorder=0)


def label_panel(ax, letter, x=-0.16, y=1.10):
    ax.text(x, y, letter, transform=ax.transAxes,
            fontsize=13, fontweight="bold", va="top", ha="left")


def tidy_ax(ax, ylabel=None, xlabel=None):
    if ylabel: ax.set_ylabel(ylabel)
    if xlabel: ax.set_xlabel(xlabel)
    ax.yaxis.set_major_locator(MaxNLocator(nbins=4, prune="both"))
    ax.yaxis.set_minor_locator(AutoMinorLocator(2))
    ax.xaxis.set_minor_locator(AutoMinorLocator(2))


def mean_sem_arr(arrays):
    """Stack list of 1-D arrays → (mean, SEM) arrays."""
    mat = np.vstack(arrays)
    mn  = np.mean(mat, axis=0)
    se  = np.std(mat, axis=0, ddof=1) / np.sqrt(mat.shape[0]) if mat.shape[0] > 1 else np.zeros_like(mn)
    return mn, se


def mean_sem_scalar(vals):
    arr = np.asarray(vals, dtype=float)
    if arr.size == 0: return 0.0, 0.0
    return float(np.mean(arr)), (float(np.std(arr, ddof=1)/np.sqrt(len(arr))) if len(arr)>1 else 0.0)


# ═══════════════════════════════════════════════════════════════
#  LOAD DATA
# ═══════════════════════════════════════════════════════════════

def load_all():
    """Returns nested dict: data[group][cell][proto] = parsed dict."""
    loaded = {g: {} for g in GROUPS}
    stats  = {g: {} for g in GROUPS}
    n_ok   = 0

    for group, members in GROUPS.items():
        for cell in members:
            files = CELL_FILES.get(cell, {})
            cell_data = {}
            cell_stat = {}
            for proto in ["single_pulse","pulsed","continuous"]:
                fp = files.get(proto)
                d  = parse_file(fp)
                if d is not None:
                    cell_data[proto] = d
                    cell_stat[proto] = analyze(d)
                    n_ok += 1
                    print(f"  ✓  {cell:<22s}  {proto}")
                else:
                    if fp:
                        print(f"  ✗  {cell:<22s}  {proto}  (not found)")
            if cell_data:
                loaded[group][cell] = cell_data
                stats [group][cell] = cell_stat

    print(f"\n  Loaded {n_ok} files across {sum(len(v) for v in loaded.values())} cells.\n")
    return loaded, stats


# ═══════════════════════════════════════════════════════════════
#  BUILD THE FIGURE
# ═══════════════════════════════════════════════════════════════

def make_figure(data, stats):
    set_style()
    rng = np.random.default_rng(42)

    r_data = data["Rested"]
    a_data = data["Activated"]
    proto_list   = ["single_pulse", "pulsed", "continuous"]
    proto_names  = proto_list
    nr_total     = len(r_data)
    na_total     = len(a_data)

    # ── shared helpers ──────────────────────────────────────────
    def collect_traces(group_data, proto, key):
        out = []
        for cell, dd in group_data.items():
            d = dd.get(proto)
            if d and key in d:
                out.append((d["t"], d[key]))
        return out

    def interp_mean_sem(traces):
        if not traces: return None, None, None
        t_ref    = min(traces, key=lambda x: len(x[0]))[0]
        interped = [np.interp(t_ref, tr[0], tr[1]) for tr in traces]
        mn, se   = mean_sem_arr(interped)
        return t_ref, mn, se

    def ref_fus(group_data, proto):
        for cell, dd in group_data.items():
            d = dd.get(proto)
            if d: return d["P"], d["t"]
        return None, None

    r_stats = stats["Rested"]
    a_stats = stats["Activated"]

    def collect_from_stats(stat_dict, proto, key, scale=1.0):
        return [v[proto][key]*scale for v in stat_dict.values()
                if v.get(proto) and key in v[proto]]

    leg_patches = [
        mpatches.Patch(facecolor=COL_R, alpha=0.80, label="Rested"),
        mpatches.Patch(facecolor=COL_A, alpha=0.80, label="Activated"),
    ]

    def add_leg(ax, loc="upper left"):
        ax.legend(handles=leg_patches, fontsize=9,
                  loc=loc, borderpad=0.4, labelspacing=0.25)

    # ════════════════════════════════════════════════════════════
    #  FIGURES 1-3: V + Ca traces, one figure per protocol
    # ════════════════════════════════════════════════════════════
    for ci, proto in enumerate(proto_list):
        fig, (ax_v, ax_ca) = plt.subplots(2, 1, figsize=(7, 6),
                                           sharex=True,
                                           gridspec_kw={"hspace": 0.10,
                                                        "left": 0.14, "right": 0.96,
                                                        "top": 0.91, "bottom": 0.09})

        Pfus, tfus = ref_fus(r_data, proto)
        if Pfus is None: Pfus, tfus = ref_fus(a_data, proto)
        if Pfus is not None:
            shade_fus(ax_v,  Pfus, tfus)
            shade_fus(ax_ca, Pfus, tfus)

        # individual traces
        for cell, dd in r_data.items():
            d = dd.get(proto)
            if d:
                ax_v .plot(d["t"], d["V_dend"],           color=COL_R_L, lw=0.5, alpha=0.65, zorder=2)
                ax_ca.plot(d["t"], d["Ca_dend"]*CA_SCALE, color=COL_R_L, lw=0.5, alpha=0.65, zorder=2)
        for cell, dd in a_data.items():
            d = dd.get(proto)
            if d:
                ax_v .plot(d["t"], d["V_dend"],           color=COL_A_L, lw=0.5, alpha=0.65, zorder=2)
                ax_ca.plot(d["t"], d["Ca_dend"]*CA_SCALE, color=COL_A_L, lw=0.5, alpha=0.65, zorder=2)

        # mean ± SEM
        nr = sum(1 for c in r_data if r_data[c].get(proto))
        na = sum(1 for c in a_data if a_data[c].get(proto))
        t_r, mn_vr, se_vr = interp_mean_sem(collect_traces(r_data, proto, "V_dend"))
        t_r, mn_cr, se_cr = interp_mean_sem(collect_traces(r_data, proto, "Ca_dend"))
        t_a, mn_va, se_va = interp_mean_sem(collect_traces(a_data, proto, "V_dend"))
        t_a, mn_ca, se_ca = interp_mean_sem(collect_traces(a_data, proto, "Ca_dend"))

        if t_r is not None:
            ax_v .fill_between(t_r, mn_vr-se_vr, mn_vr+se_vr, color=COL_R, alpha=0.18, lw=0, zorder=3)
            ax_v .plot(t_r, mn_vr, color=COL_R, lw=1.8, zorder=4, label=f"Rested (n={nr})")
            ax_ca.fill_between(t_r, (mn_cr-se_cr)*CA_SCALE, (mn_cr+se_cr)*CA_SCALE,
                               color=COL_R, alpha=0.18, lw=0, zorder=3)
            ax_ca.plot(t_r, mn_cr*CA_SCALE, color=COL_R, lw=1.8, zorder=4, label=f"Rested (n={nr})")
        if t_a is not None:
            ax_v .fill_between(t_a, mn_va-se_va, mn_va+se_va, color=COL_A, alpha=0.18, lw=0, zorder=3)
            ax_v .plot(t_a, mn_va, color=COL_A, lw=1.8, zorder=4, label=f"Activated (n={na})")
            ax_ca.fill_between(t_a, (mn_ca-se_ca)*CA_SCALE, (mn_ca+se_ca)*CA_SCALE,
                               color=COL_A, alpha=0.18, lw=0, zorder=3)
            ax_ca.plot(t_a, mn_ca*CA_SCALE, color=COL_A, lw=1.8, zorder=4, label=f"Activated (n={na})")

        tidy_ax(ax_v,  ylabel=r"$V_\mathrm{dend}$ (mV)")
        tidy_ax(ax_ca, ylabel=r"$[\mathrm{Ca}^{2+}]_i$" + f" ({CA_UNIT})", xlabel="Time (ms)")
        ax_v.tick_params(labelbottom=False)
        ax_v .legend(loc="lower right", fontsize=9, borderpad=0.4, labelspacing=0.25)
        ax_ca.legend(loc="lower right", fontsize=9, borderpad=0.4, labelspacing=0.25)
        label_panel(ax_v, ["A","B","C"][ci])

        fig.suptitle(f"Rested vs Activated  —  {PROTO_LABEL[proto]}",
                     fontsize=12, fontweight="bold", y=0.97)
        fig.align_ylabels([ax_v, ax_ca])

        fname = f"{OUTPUT_FILE}_traces_{proto}.png"
        fig.savefig(fname, dpi=300)
        print(f"  Saved -> {fname}")
        plt.show()

    # ════════════════════════════════════════════════════════════
    #  FIGURE 4: Peak [Ca] bar + scatter  (panel D)
    # ════════════════════════════════════════════════════════════
    fig, ax = plt.subplots(figsize=(5.5, 4.5),
                           gridspec_kw={"left":0.16,"right":0.96,"top":0.90,"bottom":0.12})
    x = np.arange(len(proto_names))
    w = 0.30
    label_panel(ax, "D")

    for i, proto in enumerate(proto_names):
        rv = collect_from_stats(r_stats, proto, "ca_pk", CA_SCALE)
        av = collect_from_stats(a_stats, proto, "ca_pk", CA_SCALE)
        rm, rs = mean_sem_scalar(rv)
        am, as_ = mean_sem_scalar(av)

        ax.bar(i-w/2, rm, w, color=COL_R, alpha=0.75,
               yerr=rs, capsize=3, error_kw={"lw":0.9,"capthick":0.9,"ecolor":COL_R},
               linewidth=0, zorder=3)
        ax.bar(i+w/2, am, w, color=COL_A, alpha=0.75,
               yerr=as_, capsize=3, error_kw={"lw":0.9,"capthick":0.9,"ecolor":COL_A},
               linewidth=0, zorder=3)
        if rv:
            jit = rng.uniform(-0.07,0.07,len(rv))
            ax.scatter(np.full(len(rv),i-w/2)+jit, rv,
                       s=18, color="white", edgecolors=COL_R, linewidths=0.8, zorder=6)
        if av:
            jit = rng.uniform(-0.07,0.07,len(av))
            ax.scatter(np.full(len(av),i+w/2)+jit, av,
                       s=18, color="white", edgecolors=COL_A, linewidths=0.8, zorder=6)

    ax.set_xticks(x)
    ax.set_xticklabels([PROTO_SHORT[p] for p in proto_names])
    tidy_ax(ax, ylabel=r"Peak $[\mathrm{Ca}^{2+}]_i$" + f" ({CA_UNIT})")
    add_leg(ax, loc="upper right")
    # extend ylim so outlier dots don't clip at top
    ylo, yhi = ax.get_ylim()
    ax.set_ylim(0, yhi * 1.20)
    fig.suptitle("Peak Intracellular Calcium", fontsize=12, fontweight="bold", y=0.96)

    fname = f"{OUTPUT_FILE}_peak_Ca.png"
    fig.savefig(fname, dpi=300)
    print(f"  Saved -> {fname}")
    plt.show()

    # ════════════════════════════════════════════════════════════
    #  FIGURE 5: Delta-V bar + scatter  (panel E)
    # ════════════════════════════════════════════════════════════
    fig, ax = plt.subplots(figsize=(5.5, 4.5),
                           gridspec_kw={"left":0.16,"right":0.96,"top":0.90,"bottom":0.12})
    label_panel(ax, "E")

    for i, proto in enumerate(proto_names):
        rv = collect_from_stats(r_stats, proto, "dv", 1.0)
        av = collect_from_stats(a_stats, proto, "dv", 1.0)
        rm, rs  = mean_sem_scalar(rv)
        am, as_ = mean_sem_scalar(av)

        ax.bar(i-w/2, rm, w, color=COL_R, alpha=0.75,
               yerr=rs, capsize=3, error_kw={"lw":0.9,"capthick":0.9,"ecolor":COL_R},
               linewidth=0, zorder=3)
        ax.bar(i+w/2, am, w, color=COL_A, alpha=0.75,
               yerr=as_, capsize=3, error_kw={"lw":0.9,"capthick":0.9,"ecolor":COL_A},
               linewidth=0, zorder=3)
        if rv:
            jit = rng.uniform(-0.07,0.07,len(rv))
            ax.scatter(np.full(len(rv),i-w/2)+jit, rv,
                       s=18, color="white", edgecolors=COL_R, linewidths=0.8, zorder=6)
        if av:
            jit = rng.uniform(-0.07,0.07,len(av))
            ax.scatter(np.full(len(av),i+w/2)+jit, av,
                       s=18, color="white", edgecolors=COL_A, linewidths=0.8, zorder=6)

    ax.set_xticks(x)
    ax.set_xticklabels([PROTO_SHORT[p] for p in proto_names])
    tidy_ax(ax, ylabel=r"$\Delta V_\mathrm{dend}$ (mV)")
    add_leg(ax, loc="upper right")
    ylo, yhi = ax.get_ylim()
    ax.set_ylim(0, yhi * 1.20)
    fig.suptitle("Peak Depolarisation", fontsize=12, fontweight="bold", y=0.96)

    fname = f"{OUTPUT_FILE}_delta_V.png"
    fig.savefig(fname, dpi=300)
    print(f"  Saved -> {fname}")
    plt.show()

    # ════════════════════════════════════════════════════════════
    #  FIGURES 6-9: one figure per channel  (panels F-I)
    # ════════════════════════════════════════════════════════════
    ch_bases  = ["ipiezo1","ipiezo2","itrpv4","itrpa1"]
    ch_letters = ["F","G","H","I"]

    def get_ch_traces(group_data, base):
        out = []
        for cell, dd in group_data.items():
            d = dd.get("pulsed")
            if d is None: continue
            for sfx in ["_d",""]:
                k = base+sfx
                if k in d:
                    out.append((d["t"], d[k])); break
        return out

    for ci, (base, letter) in enumerate(zip(ch_bases, ch_letters)):
        cc = CH_COLORS[base]
        fig, ax = plt.subplots(figsize=(7, 4),
                               gridspec_kw={"left":0.14,"right":0.96,"top":0.90,"bottom":0.12})

        Pfus, tfus = ref_fus(r_data, "pulsed")
        if Pfus is not None: shade_fus(ax, Pfus, tfus)

        # individual traces
        for cell, dd in r_data.items():
            d = dd.get("pulsed")
            if d is None: continue
            for sfx in ["_d",""]:
                k = base+sfx
                if k in d:
                    ax.plot(d["t"], d[k], color=COL_R_L, lw=0.5, alpha=0.65, zorder=2)
                    break
        for cell, dd in a_data.items():
            d = dd.get("pulsed")
            if d is None: continue
            for sfx in ["_d",""]:
                k = base+sfx
                if k in d:
                    ax.plot(d["t"], d[k], color=COL_A_L, lw=0.5, alpha=0.65, zorder=2)
                    break

        # mean ± SEM
        t_r, mn_r, se_r = interp_mean_sem(get_ch_traces(r_data, base))
        t_a, mn_a, se_a = interp_mean_sem(get_ch_traces(a_data, base))

        if t_r is not None:
            ax.fill_between(t_r, mn_r-se_r, mn_r+se_r, color=COL_R, alpha=0.18, lw=0, zorder=3)
            ax.plot(t_r, mn_r, color=COL_R, lw=1.8, zorder=4,
                    label=f"Rested (n={nr_total})")
        if t_a is not None:
            ax.fill_between(t_a, mn_a-se_a, mn_a+se_a, color=COL_A, alpha=0.18, lw=0, zorder=3)
            ax.plot(t_a, mn_a, color=COL_A, lw=1.8, zorder=4,
                    label=f"Activated (n={na_total})")

        ax.spines["left"].set_color(cc)
        ax.tick_params(axis="y", colors=cc)
        tidy_ax(ax, ylabel=r"$I$ (mA/cm$^2$)", xlabel="Time (ms)")
        ax.yaxis.label.set_color(cc)
        ax.legend(loc="lower right", fontsize=9, borderpad=0.4, labelspacing=0.25)
        label_panel(ax, letter)

        fig.suptitle(f"{CH_LABELS[base]} Current  —  Pulsed FUS  (Rested vs Activated)",
                     fontsize=12, fontweight="bold", y=0.97)

        fname = f"{OUTPUT_FILE}_channel_{base}.png"
        fig.savefig(fname, dpi=300)
        print(f"  Saved -> {fname}")
        plt.show()

    print("\nDone. All figures shown and saved.")


# ═══════════════════════════════════════════════════════════════
#  MAIN  — runs when you hit Run in Spyder or python script.py
# ═══════════════════════════════════════════════════════════════

import matplotlib
matplotlib.use("Qt5Agg")   # opens real windows in Spyder; falls back gracefully
plt.ion()                  # interactive mode — each plt.show() pops a window immediately

print("=" * 60)
print("  FUS Comparison Figure")
print("=" * 60)

# ── Quick path check before doing any work ──
print("\nChecking data paths...")
missing, found = 0, 0
for cell, files in CELL_FILES.items():
    for proto, fp in files.items():
        if os.path.exists(fp):
            found += 1
        else:
            print(f"  NOT FOUND: {fp}")
            missing += 1

print(f"\n  Found: {found}  |  Missing: {missing}")

if found == 0:
    print("\n⚠  No data files found at all.")
    print("   Check that the paths in CELL_FILES match your actual folder structure.")
    print("   Tip: open one of the paths in Windows Explorer to verify.")
else:
    print("\nLoading data...")
    data, stats = load_all()

    n_cells = sum(len(v) for v in data.values())
    if n_cells == 0:
        print("\n⚠  Files found on disk but could not be parsed.")
        print("   Check that they are plain text with numeric columns.")
    else:
        print("Building figures...")
        make_figure(data, stats)
