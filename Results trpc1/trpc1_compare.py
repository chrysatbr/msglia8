"""
TRPC1 Microglia SOCE – Pathology vs Physiology
Journal-quality analysis script  v3
================================================
3 activated (pathology) vs 3 rested (physiology) cells

Each figure shows:
  - 3 individual cell traces per group (distinct shades, clearly visible)
  - Bold mean line
  - +/- SD shading

Metrics: amplitude, kinetics, Ca charge, CDI, voltage
Stats  : Welch t-test + Mann-Whitney U + Cohen's d

Figures saved as 300 dpi PNG + SVG:
  Fig1  - Time series: ER, STIM1, m, h, ica, voltage
  Fig2  - Ionic currents: ica, ina, ik, itotal
  Fig3  - SOCE cascade twin-axis (ER + m)
  Fig4  - CDI gate h
  Fig5  - Cumulative Ca2+ charge entry
  Fig6  - Bar plots: amplitude metrics (2x4)
  Fig7  - Bar plots: kinetic + charge metrics (2x4)
  Fig8  - Correlation heatmap

Output also: statistics_summary.txt
"""

import os
import warnings
import numpy as np
import matplotlib
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import matplotlib.gridspec as gridspec
from matplotlib.lines import Line2D
from matplotlib.ticker import AutoMinorLocator
from scipy import stats
from scipy.integrate import cumulative_trapezoid

warnings.filterwarnings("ignore")


# ══════════════════════════════════════════════════════════════════════════════
# USER CONFIG – change these paths before running
# ══════════════════════════════════════════════════════════════════════════════
SAVE_DIR = r"C:\Users\xrysa\msglia8\Results trpc1"

PATH_FILES = [
    r"C:\Users\xrysa\msglia8\Results trpc1\pathology\TRPC1_microglia_dynamics_pathology1.txt",
    r"C:\Users\xrysa\msglia8\Results trpc1\pathology\TRPC1_microglia_dynamics_pathology2.txt",
    r"C:\Users\xrysa\msglia8\Results trpc1\pathology\TRPC1_microglia_dynamics_pathology3.txt",
]
PHYS_FILES = [
    r"C:\Users\xrysa\msglia8\Results trpc1\physiology\TRPC1_microglia_dynamics_physiology1.txt",
    r"C:\Users\xrysa\msglia8\Results trpc1\physiology\TRPC1_microglia_dynamics_physiology2.txt",
    r"C:\Users\xrysa\msglia8\Results trpc1\physiology\TRPC1_microglia_dynamics_physiology3.txt",
]
# ══════════════════════════════════════════════════════════════════════════════


# ── COLOURS ───────────────────────────────────────────────────────────────────
COL_PATH      = "#922B21"
COL_PHYS      = "#154360"
SHADES_PATH   = ["#F1948A", "#E74C3C", "#922B21"]
SHADES_PHYS   = ["#7FB3D3", "#2980B9", "#154360"]
COL_PATH_FILL = "#F1948A"
COL_PHYS_FILL = "#7FB3D3"
ALPHA_IND     = 0.85
ALPHA_FILL    = 0.18


# ── JOURNAL STYLE ─────────────────────────────────────────────────────────────
matplotlib.rcParams.update({
    "font.family":        "Arial",
    "font.size":          7,
    "axes.titlesize":     8,
    "axes.labelsize":     7,
    "axes.linewidth":     0.6,
    "axes.spines.top":    False,
    "axes.spines.right":  False,
    "xtick.major.width":  0.6,
    "ytick.major.width":  0.6,
    "xtick.major.size":   2.5,
    "ytick.major.size":   2.5,
    "xtick.minor.width":  0.4,
    "ytick.minor.width":  0.4,
    "xtick.minor.size":   1.5,
    "ytick.minor.size":   1.5,
    "xtick.direction":    "out",
    "ytick.direction":    "out",
    "legend.frameon":     False,
    "legend.fontsize":    6,
    "legend.handlelength":1.5,
    "lines.linewidth":    1.0,
    "pdf.fonttype":       42,
    "svg.fonttype":       "none",
    "figure.dpi":         150,
    "savefig.dpi":        300,
})

T_LABEL = "Time (ms)  [1 ms = 1 min real time]"
C = dict(t=0, v=1, tnfa=2, m=3, h=4, er=5, stim1=6,
         ica=7, ina=8, ik=9, itotal=10)


# ── DATA LOADING ──────────────────────────────────────────────────────────────
def load_file(path):
    rows = []
    with open(path, encoding="utf-8") as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            vals = line.strip().split()
            if len(vals) == 11:
                try:
                    rows.append([float(x) for x in vals])
                except ValueError:
                    pass
    return np.array(rows)

print("\nVerifying and loading files ...")
path_data = []
phys_data = []

for label, file_list, data_list in [
        ("PATHOLOGY",  PATH_FILES, path_data),
        ("PHYSIOLOGY", PHYS_FILES, phys_data)]:
    for fpath in file_list:
        exists = os.path.isfile(fpath)
        d = load_file(fpath) if exists else np.array([])
        n = len(d)
        ok = exists and n > 0
        print(f"  [{'OK' if ok else 'ERROR'}] {label}  {os.path.basename(fpath)}"
              f"  rows={n}"
              + (f"  t=[{d[0,0]:.0f}-{d[-1,0]:.0f}]ms"
                 f"  m_max={np.max(d[:,3]):.4f}"
                 f"  er_min={np.min(d[:,5]):.4f}" if ok else "  FILE NOT FOUND"))
        if not ok:
            raise FileNotFoundError(f"Problem with: {fpath}")
        data_list.append(d)

N_CELLS = len(path_data)
t_axis  = path_data[0][:, C["t"]]
dt      = float(t_axis[1] - t_axis[0])
print(f"\n  Loaded {N_CELLS}+{N_CELLS} cells, {len(t_axis)} timepoints, dt={dt} ms")


# ── METRIC EXTRACTION ─────────────────────────────────────────────────────────
STIM1_THRESH = 1e-4
M_THRESH     = 1e-4

def extract_all_metrics(data_list):
    rec = {k: [] for k in [
        "er_min", "er_at_end",
        "stim1_max", "m_max", "h_min",
        "ica_peak", "ina_peak", "ik_peak", "itotal_peak",
        "v_depol",
        "stim1_onset", "stim1_peak_t", "stim1_end", "stim1_dur",
        "m_peak_t", "m_rise10_90",
        "er_recovery_t",
        "ca_charge",
        "h_drop", "h_recovery_t",
    ]}

    for d in data_list:
        t   = d[:, C["t"]]
        er  = d[:, C["er"]]
        s1  = d[:, C["stim1"]]
        m   = d[:, C["m"]]
        h   = d[:, C["h"]]
        ica = d[:, C["ica"]]
        ina = d[:, C["ina"]]
        ik  = d[:, C["ik"]]
        it  = d[:, C["itotal"]]
        v   = d[:, C["v"]]

        rec["er_min"].append(float(np.min(er)))
        rec["er_at_end"].append(float(er[-1]))
        rec["stim1_max"].append(float(np.max(s1)))
        rec["m_max"].append(float(np.max(m)))
        rec["h_min"].append(float(np.min(h)))
        rec["ica_peak"].append(float(np.abs(np.min(ica))))
        rec["ina_peak"].append(float(np.abs(np.min(ina))))
        rec["ik_peak"].append(float(np.abs(np.max(ik))))
        rec["itotal_peak"].append(float(np.abs(np.min(it))))
        rec["v_depol"].append(float(np.max(v) - v[0]))

        active_idx = np.where(s1 > STIM1_THRESH)[0]
        if len(active_idx) > 0:
            rec["stim1_onset"].append(float(t[active_idx[0]]))
            rec["stim1_peak_t"].append(float(t[np.argmax(s1)]))
            rec["stim1_end"].append(float(t[active_idx[-1]]))
            rec["stim1_dur"].append(float(t[active_idx[-1]] - t[active_idx[0]]))
        else:
            rec["stim1_onset"].append(np.nan)
            rec["stim1_peak_t"].append(np.nan)
            rec["stim1_end"].append(np.nan)
            rec["stim1_dur"].append(0.0)

        m_pk = np.max(m)
        if m_pk > M_THRESH:
            idx_10 = np.where(m >= 0.10 * m_pk)[0]
            idx_90 = np.where(m >= 0.90 * m_pk)[0]
            rec["m_peak_t"].append(float(t[np.argmax(m)]))
            if len(idx_10) and len(idx_90):
                rec["m_rise10_90"].append(float(t[idx_90[0]] - t[idx_10[0]]))
            else:
                rec["m_rise10_90"].append(np.nan)
        else:
            rec["m_peak_t"].append(np.nan)
            rec["m_rise10_90"].append(np.nan)

        er_base = er[99]
        post_pk = np.argmin(er)
        recovery_idx = np.where((t > t[post_pk]) & (er >= 0.90 * er_base))[0]
        rec["er_recovery_t"].append(
            float(t[recovery_idx[0]]) if len(recovery_idx) else np.nan)

        ica_inward = np.where(ica < 0, -ica, 0.0)
        rec["ca_charge"].append(float(np.trapz(ica_inward, t)))

        h0 = h[0]
        rec["h_drop"].append(float(h0 - np.min(h)))
        post_h_min = np.argmin(h)
        h_rec_idx = np.where((t > t[post_h_min]) & (h >= 0.90 * h0))[0]
        rec["h_recovery_t"].append(
            float(t[h_rec_idx[0]]) if len(h_rec_idx) else np.nan)

    return {k: np.array(v, dtype=float) for k, v in rec.items()}


print("Extracting metrics ...")
sp = extract_all_metrics(path_data)
sr = extract_all_metrics(phys_data)


# ── STATISTICS ────────────────────────────────────────────────────────────────
def cohens_d(a, b):
    a = a[~np.isnan(a)]; b = b[~np.isnan(b)]
    n1, n2 = len(a), len(b)
    if n1 < 2 or n2 < 2:
        return np.nan
    pooled = np.sqrt(((n1-1)*np.std(a, ddof=1)**2 +
                      (n2-1)*np.std(b, ddof=1)**2) / (n1+n2-2))
    return float((np.nanmean(a) - np.nanmean(b)) / pooled) if pooled > 0 else np.nan

def run_stats(a, b):
    a = a[~np.isnan(a)]; b = b[~np.isnan(b)]
    if len(a) < 2 or len(b) < 2:
        return dict(t_p=np.nan, mw_p=np.nan, d=np.nan)
    _, tp = stats.ttest_ind(a, b, equal_var=False)
    try:
        _, mp = stats.mannwhitneyu(a, b, alternative="two-sided")
    except Exception:
        mp = np.nan
    return dict(t_p=float(tp), mw_p=float(mp), d=cohens_d(a, b))

metric_labels = {
    "er_min":       ("ER Ca minimum",          "a.u."),
    "stim1_max":    ("STIM1 max",              "a.u."),
    "m_max":        ("Open prob max (m)",       "a.u."),
    "h_min":        ("CDI gate h min",          "a.u."),
    "ica_peak":     ("|ica| peak",             "mA/cm2"),
    "ina_peak":     ("|ina| peak",             "mA/cm2"),
    "ik_peak":      ("|ik| peak",              "mA/cm2"),
    "itotal_peak":  ("|itotal| peak",          "mA/cm2"),
    "v_depol":      ("Depolarisation",         "mV"),
    "stim1_onset":  ("STIM1 onset",            "ms"),
    "stim1_peak_t": ("STIM1 peak time",        "ms"),
    "stim1_dur":    ("STIM1 duration",         "ms"),
    "m_peak_t":     ("m peak time",            "ms"),
    "m_rise10_90":  ("m rise time 10-90%",     "ms"),
    "er_recovery_t":("ER recovery time",       "ms"),
    "ca_charge":    ("Ca2+ charge int|ica|dt", "mA*ms/cm2"),
    "h_drop":       ("CDI h drop",             "a.u."),
    "h_recovery_t": ("CDI h recovery time",    "ms"),
}

print("\n-- Statistics -------------------------------------------------------")
print(f"{'Metric':<30} {'Path mean':>10} {'Path SD':>9} "
      f"{'Phys mean':>10} {'Phys SD':>9}  "
      f"{'Welch p':>9}  {'MWU p':>9}  {'d':>6}")
print("-"*100)
stat_results = {}
for key, (lbl, unit) in metric_labels.items():
    a, b = sp[key], sr[key]
    res  = run_stats(a, b)
    stat_results[key] = res
    pm, ps = np.nanmean(a), np.nanstd(a, ddof=1)
    rm, rs = np.nanmean(b), np.nanstd(b, ddof=1)
    sig = "**" if res["t_p"] < 0.01 else ("*" if res["t_p"] < 0.05 else "  ")
    print(f"  {lbl:<28} {pm:>10.4f} {ps:>9.4f} "
          f"{rm:>10.4f} {rs:>9.4f}  "
          f"{res['t_p']:>8.4f}{sig}  {res['mw_p']:>9.4f}  {res['d']:>6.2f}")


# ── PLOTTING HELPERS ──────────────────────────────────────────────────────────
def mean_sd(dl, col):
    mat = np.column_stack([d[:, col] for d in dl])
    return mat.mean(axis=1), mat.std(axis=1, ddof=1)

def plot_ts(ax, dl, col, shades, col_mean, col_fill, cell_labels=False):
    for i, (d, shade) in enumerate(zip(dl, shades)):
        ax.plot(t_axis, d[:, col],
                color=shade,
                alpha=ALPHA_IND,
                linewidth=0.9,
                zorder=2,
                label=f"Cell {i+1}" if cell_labels else "_")
    mu, sd = mean_sd(dl, col)
    ax.plot(t_axis, mu, color=col_mean, linewidth=2.0, zorder=4, label="_")
    ax.fill_between(t_axis, mu - sd, mu + sd,
                    color=col_fill, alpha=ALPHA_FILL, zorder=3)
    return mu, sd

def add_stim_onset(ax):
    ax.axvline(100, color="#aaa", linewidth=0.5, linestyle=":", zorder=0)

def polish(ax):
    ax.xaxis.set_minor_locator(AutoMinorLocator(5))
    ax.yaxis.set_minor_locator(AutoMinorLocator(5))

def sig_text(pval):
    if   pval < 0.001: return "***"
    elif pval < 0.01:  return "**"
    elif pval < 0.05:  return "*"
    return "ns"

def sig_bracket(ax, x0, x1, y, pval, fs=6.5):
    ax.annotate("", xy=(x1, y), xytext=(x0, y),
                arrowprops=dict(arrowstyle="-", color="black", lw=0.6))
    ax.text((x0+x1)/2, y, sig_text(pval),
            ha="center", va="bottom", fontsize=fs)

def bar_panel(ax, vp, vr, ylabel, unit, pval, cd):
    for xi, vv, cc, shades in [
            (0, vp, COL_PATH, SHADES_PATH),
            (1, vr, COL_PHYS, SHADES_PHYS)]:
        ax.bar(xi, np.nanmean(vv), width=0.45,
               color=cc, alpha=0.80, zorder=2,
               linewidth=0, edgecolor="none")
        ax.errorbar(xi, np.nanmean(vv), yerr=np.nanstd(vv, ddof=1),
                    fmt="none", color="#222",
                    capsize=3, capthick=0.7, linewidth=0.7, zorder=4)
        jitter = np.array([-0.12, 0.0, 0.12])
        for j, (v, shade) in enumerate(zip(vv, shades)):
            if not np.isnan(v):
                ax.scatter(xi + jitter[j], v,
                           s=22, color=shade, zorder=5,
                           edgecolors="white", linewidths=0.8, alpha=0.95)
    ymax  = max(np.nanmax(vp), np.nanmax(vr))
    ymin  = min(np.nanmin(vp), np.nanmin(vr))
    yspan = ymax - ymin if ymax != ymin else abs(ymax) * 0.1
    sig_bracket(ax, 0, 1, ymax + yspan * 0.22, pval)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["Path.", "Phys."], fontsize=6)
    ax.set_ylabel(f"{ylabel}\n({unit})", fontsize=6, labelpad=2)
    ax.set_xlim(-0.55, 1.55)
    ax.text(0.97, 0.04, f"d = {cd:.2f}",
            transform=ax.transAxes,
            ha="right", va="bottom", fontsize=5.5, color="#555")
    polish(ax)

# Shared legend handles
legend_cells_path = [
    Line2D([0],[0], color=c, lw=1.5, label=f"Path. cell {i+1}")
    for i, c in enumerate(SHADES_PATH)]
legend_cells_phys = [
    Line2D([0],[0], color=c, lw=1.5, label=f"Phys. cell {i+1}")
    for i, c in enumerate(SHADES_PHYS)]
legend_mean = [
    Line2D([0],[0], color=COL_PATH, lw=2.5, label="Path. mean"),
    Line2D([0],[0], color=COL_PHYS, lw=2.5, label="Phys. mean"),
]
legend_group = [
    mpatches.Patch(facecolor=COL_PATH, edgecolor="none",
                   label="Activated / pathology"),
    mpatches.Patch(facecolor=COL_PHYS, edgecolor="none",
                   label="Rested / physiology"),
]

os.makedirs(SAVE_DIR, exist_ok=True)

def save_fig(fig, name):
    p = os.path.join(SAVE_DIR, name)
    fig.savefig(p,                         bbox_inches="tight")
    fig.savefig(p.replace(".png", ".svg"), bbox_inches="tight")
    print(f"  Saved: {name}")
    plt.close(fig)


# ══════════════════════════════════════════════════════════════════════════════
# FIG 1 – Time series: ER, STIM1, m, h, ica, voltage
# ══════════════════════════════════════════════════════════════════════════════
print("\nGenerating figures ...")

fig1 = plt.figure(figsize=(7.0, 9.5))
gs1  = gridspec.GridSpec(6, 1, hspace=0.10, figure=fig1,
                         top=0.93, bottom=0.07, left=0.16, right=0.95)
axes1 = [fig1.add_subplot(gs1[i]) for i in range(6)]

panels1 = [
    (C["er"],    "ER Ca\ncontent (a.u.)",   True,  0.3),
    (C["stim1"], "STIM1 (a.u.)",            False, None),
    (C["m"],     "Open prob\nm (a.u.)",     False, None),
    (C["h"],     "CDI gate\nh (a.u.)",      False, None),
    (C["ica"],   "ica (mA/cm2)",            False, None),
    (C["v"],     "Voltage (mV)",            False, None),
]

for i, (ax, (col, ylabel, thresh, tv)) in enumerate(zip(axes1, panels1)):
    plot_ts(ax, path_data, col, SHADES_PATH, COL_PATH, COL_PATH_FILL,
            cell_labels=(i == 0))
    plot_ts(ax, phys_data, col, SHADES_PHYS, COL_PHYS, COL_PHYS_FILL,
            cell_labels=(i == 0))
    add_stim_onset(ax)
    if thresh and tv is not None:
        ax.axhline(tv, color="#777", linewidth=0.5, linestyle="--")
    ax.set_ylabel(ylabel, fontsize=6.5, labelpad=3)
    polish(ax)
    if i < 5:
        plt.setp(ax.get_xticklabels(), visible=False)
    else:
        ax.set_xlabel(T_LABEL, fontsize=7)

axes1[0].legend(
    handles=(legend_cells_path + [legend_mean[0]] +
             legend_cells_phys + [legend_mean[1]] +
             [Line2D([0],[0], color="#777", lw=0.5, ls="--",
                     label="STIM1 threshold")]),
    loc="upper right", fontsize=5.5, ncol=2, columnspacing=0.7)

fig1.align_ylabels(axes1)
fig1.text(0.55, 0.96, "TRPC1 SOCE dynamics",
          ha="center", fontsize=9, fontweight="bold",
          transform=fig1.transFigure)
save_fig(fig1, "Fig1_timeseries.png")


# ══════════════════════════════════════════════════════════════════════════════
# FIG 2 – Ionic currents
# ══════════════════════════════════════════════════════════════════════════════
fig2 = plt.figure(figsize=(7.0, 6.5))
gs2  = gridspec.GridSpec(4, 1, hspace=0.10, figure=fig2,
                         top=0.92, bottom=0.09, left=0.16, right=0.95)
axes2 = [fig2.add_subplot(gs2[i]) for i in range(4)]

for i, (ax, (col, ylabel)) in enumerate(zip(axes2, [
        (C["ica"],    "ica (mA/cm2)"),
        (C["ina"],    "ina (mA/cm2)"),
        (C["ik"],     "ik (mA/cm2)"),
        (C["itotal"], "itotal (mA/cm2)")])):
    plot_ts(ax, path_data, col, SHADES_PATH, COL_PATH, COL_PATH_FILL)
    plot_ts(ax, phys_data, col, SHADES_PHYS, COL_PHYS, COL_PHYS_FILL)
    ax.axhline(0, color="#ccc", linewidth=0.4, zorder=0)
    add_stim_onset(ax)
    ax.set_ylabel(ylabel, fontsize=6.5, labelpad=3)
    polish(ax)
    if i < 3:
        plt.setp(ax.get_xticklabels(), visible=False)
    else:
        ax.set_xlabel(T_LABEL, fontsize=7)

axes2[0].legend(
    handles=(legend_cells_path + [legend_mean[0]] +
             legend_cells_phys + [legend_mean[1]]),
    loc="lower right", fontsize=5.5, ncol=2, columnspacing=0.7)
fig2.align_ylabels(axes2)
fig2.text(0.55, 0.95, "Ionic currents",
          ha="center", fontsize=9, fontweight="bold",
          transform=fig2.transFigure)
save_fig(fig2, "Fig2_currents.png")


# ══════════════════════════════════════════════════════════════════════════════
# FIG 3 – SOCE cascade twin-axis
# ══════════════════════════════════════════════════════════════════════════════
fig3, ax3 = plt.subplots(figsize=(7.0, 3.0))
fig3.subplots_adjust(left=0.13, right=0.87, top=0.88, bottom=0.16)
ax3r = ax3.twinx()
ax3r.spines["right"].set_visible(True)
ax3r.spines["top"].set_visible(False)

for dl, shades, cm, cf in [
        (path_data, SHADES_PATH, COL_PATH, COL_PATH_FILL),
        (phys_data, SHADES_PHYS, COL_PHYS, COL_PHYS_FILL)]:
    for d, shade in zip(dl, shades):
        ax3.plot(t_axis, d[:, C["er"]],
                 color=shade, alpha=ALPHA_IND, linewidth=0.8, zorder=2)
    for d, shade in zip(dl, shades):
        ax3r.plot(t_axis, d[:, C["m"]],
                  color=shade, alpha=ALPHA_IND * 0.8,
                  linewidth=0.7, linestyle="--", zorder=2)
    mu_er, sd_er = mean_sd(dl, C["er"])
    mu_m,  sd_m  = mean_sd(dl, C["m"])
    ax3.plot(t_axis, mu_er, color=cm, linewidth=2.0, zorder=4)
    ax3.fill_between(t_axis, mu_er - sd_er, mu_er + sd_er,
                     color=cf, alpha=ALPHA_FILL, zorder=3)
    ax3r.plot(t_axis, mu_m, color=cm, linewidth=1.6,
              linestyle="--", zorder=4, alpha=0.9)
    ax3r.fill_between(t_axis, mu_m - sd_m, mu_m + sd_m,
                      color=cf, alpha=ALPHA_FILL * 0.6, zorder=3)

ax3.axhline(0.3, color="#777", linewidth=0.5, linestyle=":")
add_stim_onset(ax3)
ax3.set_xlabel(T_LABEL, fontsize=7)
ax3.set_ylabel("ER Ca content  [solid]  (a.u.)", fontsize=7)
ax3r.set_ylabel("Open probability m  [dashed]  (a.u.)", fontsize=7)
polish(ax3)
ax3.legend(
    handles=(legend_group +
             [Line2D([0],[0], color="gray", lw=1.5, label="ER (solid)"),
              Line2D([0],[0], color="gray", lw=1.2, ls="--", label="m (dashed)"),
              Line2D([0],[0], color="#777", lw=0.5, ls=":", label="STIM1 threshold")]),
    loc="upper right", fontsize=6, ncol=2)
fig3.suptitle("SOCE cascade: ER depletion -> TRPC1 channel opening",
              fontsize=9, fontweight="bold")
save_fig(fig3, "Fig3_SOCE_cascade.png")


# ══════════════════════════════════════════════════════════════════════════════
# FIG 4 – CDI gate h
# ══════════════════════════════════════════════════════════════════════════════
fig4, ax4 = plt.subplots(figsize=(7.0, 2.8))
fig4.subplots_adjust(left=0.13, right=0.95, top=0.88, bottom=0.18)
plot_ts(ax4, path_data, C["h"], SHADES_PATH, COL_PATH, COL_PATH_FILL)
plot_ts(ax4, phys_data, C["h"], SHADES_PHYS, COL_PHYS, COL_PHYS_FILL)
add_stim_onset(ax4)
ax4.set_xlabel(T_LABEL, fontsize=7)
ax4.set_ylabel("CDI gate h (a.u.)", fontsize=7)
ax4.legend(
    handles=(legend_cells_path + [legend_mean[0]] +
             legend_cells_phys + [legend_mean[1]]),
    loc="lower right", fontsize=5.5, ncol=2)
polish(ax4)
fig4.suptitle("Ca2+-dependent inactivation (CDI) gate",
              fontsize=9, fontweight="bold")
save_fig(fig4, "Fig4_CDI.png")


# ══════════════════════════════════════════════════════════════════════════════
# FIG 5 – Cumulative Ca2+ charge entry
# ══════════════════════════════════════════════════════════════════════════════
fig5, ax5 = plt.subplots(figsize=(7.0, 3.0))
fig5.subplots_adjust(left=0.13, right=0.95, top=0.88, bottom=0.18)

for dl, shades, cm, cf in [
        (path_data, SHADES_PATH, COL_PATH, COL_PATH_FILL),
        (phys_data, SHADES_PHYS, COL_PHYS, COL_PHYS_FILL)]:
    curves = []
    for d, shade in zip(dl, shades):
        ica_in = np.where(d[:, C["ica"]] < 0, -d[:, C["ica"]], 0.0)
        cum    = cumulative_trapezoid(ica_in, t_axis, initial=0)
        curves.append(cum)
        ax5.plot(t_axis, cum, color=shade,
                 alpha=ALPHA_IND, linewidth=0.9, zorder=2)
    mu_c = np.mean(curves, axis=0)
    sd_c = np.std(curves, axis=0, ddof=1)
    ax5.plot(t_axis, mu_c, color=cm, linewidth=2.0, zorder=4)
    ax5.fill_between(t_axis, mu_c - sd_c, mu_c + sd_c,
                     color=cf, alpha=ALPHA_FILL, zorder=3)

add_stim_onset(ax5)
ax5.set_xlabel(T_LABEL, fontsize=7)
ax5.set_ylabel("Cumulative Ca2+ charge\nint|ica|dt  (mA*ms/cm2)", fontsize=7)
ax5.legend(
    handles=(legend_cells_path + [legend_mean[0]] +
             legend_cells_phys + [legend_mean[1]]),
    loc="upper left", fontsize=5.5, ncol=2)
polish(ax5)
fig5.suptitle("Total Ca2+ charge entry via TRPC1",
              fontsize=9, fontweight="bold")
save_fig(fig5, "Fig5_CaCharge.png")


# ══════════════════════════════════════════════════════════════════════════════
# FIG 6 – Amplitude bar plots (2x4)
# ══════════════════════════════════════════════════════════════════════════════
amp_keys = ["er_min", "stim1_max", "m_max", "h_min",
            "ica_peak", "ina_peak", "ik_peak", "itotal_peak"]

fig6, axes6 = plt.subplots(2, 4, figsize=(7.5, 4.6))
fig6.suptitle("Amplitude metrics", fontsize=9, fontweight="bold", y=1.01)
for ax, key in zip(axes6.flat, amp_keys):
    lbl, unit = metric_labels[key]
    res = stat_results[key]
    bar_panel(ax, sp[key], sr[key], lbl, unit, res["t_p"], res["d"])
fig6.tight_layout(pad=0.9, h_pad=1.6, w_pad=0.9)
save_fig(fig6, "Fig6_amplitude_bars.png")


# ══════════════════════════════════════════════════════════════════════════════
# FIG 7 – Kinetic + charge bar plots (2x4)
# ══════════════════════════════════════════════════════════════════════════════
kin_keys = ["stim1_onset", "stim1_dur", "m_rise10_90", "er_recovery_t",
            "ca_charge",   "h_drop",    "h_recovery_t", "v_depol"]

fig7, axes7 = plt.subplots(2, 4, figsize=(7.5, 4.6))
fig7.suptitle("Kinetic, charge & CDI metrics",
              fontsize=9, fontweight="bold", y=1.01)
for ax, key in zip(axes7.flat, kin_keys):
    lbl, unit = metric_labels[key]
    res = stat_results[key]
    bar_panel(ax, sp[key], sr[key], lbl, unit, res["t_p"], res["d"])
fig7.tight_layout(pad=0.9, h_pad=1.6, w_pad=0.9)
save_fig(fig7, "Fig7_kinetic_bars.png")


# ══════════════════════════════════════════════════════════════════════════════
# FIG 8 – Correlation heatmap
# ══════════════════════════════════════════════════════════════════════════════
hm_keys = ["er_min", "stim1_max", "m_max", "h_min",
           "ica_peak", "itotal_peak", "stim1_dur",
           "ca_charge", "h_drop", "v_depol"]
hm_labels = [metric_labels[k][0] for k in hm_keys]

mat_all = np.vstack([
    np.column_stack([sp[k] for k in hm_keys]),
    np.column_stack([sr[k] for k in hm_keys]),
])

n_met  = len(hm_keys)
corr_m = np.full((n_met, n_met), np.nan)
pval_m = np.full((n_met, n_met), np.nan)
for i in range(n_met):
    for j in range(n_met):
        mask = ~(np.isnan(mat_all[:, i]) | np.isnan(mat_all[:, j]))
        if mask.sum() >= 3:
            r, p = stats.pearsonr(mat_all[mask, i], mat_all[mask, j])
            corr_m[i, j] = r
            pval_m[i, j] = p

fig8, ax8 = plt.subplots(figsize=(6.0, 5.2))
im = ax8.imshow(corr_m, cmap="RdBu_r", vmin=-1, vmax=1, aspect="auto")
cb = plt.colorbar(im, ax=ax8, fraction=0.040, pad=0.03)
cb.set_label("Pearson r", fontsize=7)
cb.ax.tick_params(labelsize=6)
ax8.set_xticks(range(n_met))
ax8.set_xticklabels(hm_labels, fontsize=5.5, rotation=45, ha="right")
ax8.set_yticks(range(n_met))
ax8.set_yticklabels(hm_labels, fontsize=5.5)
for i in range(n_met):
    for j in range(n_met):
        if not np.isnan(corr_m[i, j]):
            sig = ("**" if pval_m[i,j] < 0.01 else
                   ("*"  if pval_m[i,j] < 0.05 else ""))
            col_txt = "white" if abs(corr_m[i,j]) > 0.65 else "black"
            ax8.text(j, i, f"{corr_m[i,j]:.2f}{sig}",
                     ha="center", va="center",
                     fontsize=4.5, color=col_txt)
ax8.set_title(
    "Pearson correlation matrix  (n=6, both groups combined)\n"
    "* p<0.05   ** p<0.01",
    fontsize=7, fontweight="bold")
fig8.tight_layout()
save_fig(fig8, "Fig8_correlation_heatmap.png")


# ══════════════════════════════════════════════════════════════════════════════
# STATS TABLE -> txt
# ══════════════════════════════════════════════════════════════════════════════
out_txt = os.path.join(SAVE_DIR, "statistics_summary.txt")
with open(out_txt, "w") as f:
    f.write("TRPC1 SOCE – Statistics summary\n")
    f.write("=" * 105 + "\n")
    f.write(f"{'Metric':<30} {'Path mean':>11} {'Path SD':>10} "
            f"{'Phys mean':>11} {'Phys SD':>10}  "
            f"{'Welch p':>10}  {'MWU p':>10}  {'Cohen d':>9}\n")
    f.write("-" * 105 + "\n")
    for key, (lbl, unit) in metric_labels.items():
        a, b   = sp[key], sr[key]
        res    = stat_results[key]
        pm, ps = np.nanmean(a), np.nanstd(a, ddof=1)
        rm, rs = np.nanmean(b), np.nanstd(b, ddof=1)
        sig = " **" if res["t_p"] < 0.01 else (" * " if res["t_p"] < 0.05 else "   ")
        f.write(f"  {lbl:<28} {pm:>11.5f} {ps:>10.5f} "
                f"{rm:>11.5f} {rs:>10.5f}  "
                f"{res['t_p']:>9.4f}{sig}  {res['mw_p']:>10.4f}  "
                f"{res['d']:>9.3f}\n")

print(f"  Stats table: statistics_summary.txt")
print(f"\nDone. All files saved to: {SAVE_DIR}")
