#!/usr/bin/env python3
"""
FUS v2 Simulation Analyzer
===========================
18-column output: t, V_dend, V_soma, P, Tension, Ca_dend, Ca_soma,
                  ipiezo1_d, ipiezo2_d, itrpv4_d, itrpa1_d,
                  ipiezo1_s, ipiezo2_s, itrpv4_s, itrpa1_s,
                  F_seg, i_mech, delta_ca

Also handles 14/13/8/7/6 column legacy files gracefully.

Usage:  python FUS_analysis.py
Deps:   pip install numpy matplotlib
"""

import os, sys
import numpy as np

# ═══════════════════════════════════════════════════════════════
#  CONFIGURE FILES — one entry per cell
#  Set the folder path for each cell's simulation results.
#  Each folder should contain FUS_single_pulse.txt, FUS_pulsed.txt, FUS_continuous.txt
# ═══════════════════════════════════════════════════════════════

# ── Set results root folders ──
RESTED_ROOT    = r"Text results/rested"      # ← CHANGE
ACTIVATED_ROOT = r"Text results/activated"    # ← CHANGE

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
    # ── Activated Microglia ──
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

# ── Group definitions for rested-vs-activated comparison plots ──
GROUPS = {
    "Rested":    ["Rested 100-1",  "Rested 100-6",  "Rested 15"],
    "Activated": ["Activated m23", "Activated m30",  "Activated m32",
                  "Activated A9a", "Activated A11a", "Activated A13a"],
}
# Paired cells — these are NOT morphologically paired (different sources),
# so set to empty. The group comparison (GROUPS) is used instead.
PAIRS = []

# ═══════════════════════════════════════════════════════════════
#  OPTIONS
# ═══════════════════════════════════════════════════════════════
CA_UNIT       = "uM"           # "uM" or "nM"
SAVE_FIGURES  = True
SHOW_FIGURES  = True
OUTPUT_DIR    = "FUS_analysis_output"
DPI           = 200
FUS_ONSET_MS  = 10

# ═══════════════════════════════════════════════════════════════
#  COLUMN MAPS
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
    nc = arr.shape[1]
    if   nc >= 18: names = COLS_18
    elif nc >= 14: names = COLS_14
    elif nc >= 13: names = COLS_13
    elif nc >= 8:  names = COLS_8
    elif nc >= 7:  names = COLS_7
    else:          names = COLS_6
    return {n: arr[:, i] for i, n in enumerate(names[:nc])}

def ca_s():
    return 1e6 if CA_UNIT == "nM" else 1e3

# ═══════════════════════════════════════════════════════════════
#  ANALYSIS
# ═══════════════════════════════════════════════════════════════
def analyze(d):
    if d is None:
        return None
    t, Ca, P, V = d['t'], d['Ca_dend'], d['P'], d['V_dend']
    s = ca_s()
    bl = (t >= 3) & (t < FUS_ONSET_MS)
    if bl.sum() == 0:
        bl = slice(0, min(5, len(t)))
    ca_bl, v_bl = np.mean(Ca[bl]), np.mean(V[bl])
    fus = P > 0
    ft = t[fus] if fus.any() else np.array([])
    ca_pk, t_pk = np.max(Ca), t[np.argmax(Ca)]
    v_pk = np.max(V)
    if ft.size:
        post = t > ft[-1] + 5
        ca_post = np.mean(Ca[post]) if post.any() else ca_bl
    else:
        ca_post = ca_bl

    # detect pulses
    pulses = []
    inp = False
    for i in range(len(t)):
        if P[i] > 0 and not inp:
            inp, ps = True, i
        elif P[i] == 0 and inp:
            inp = False
            w = (t >= t[ps]) & (t <= t[i-1]+5)
            pulses.append(dict(t0=t[ps], t1=t[i-1],
                               ca_pk=np.max(Ca[w]) if w.any() else 0,
                               v_pk=np.max(V[w]) if w.any() else 0))

    gate = None
    if 'delta_ca' in d:
        gate = bool(np.all(d['delta_ca'][~fus] == 0)) if fus.any() else True

    return dict(ca_bl=ca_bl, ca_pk=ca_pk, t_pk=t_pk, ca_post=ca_post,
                v_bl=v_bl, v_pk=v_pk, dv=v_pk-v_bl,
                fus0=ft[0] if ft.size else None, fus1=ft[-1] if ft.size else None,
                n_pulses=len(pulses), pulses=pulses, gate=gate)

# ═══════════════════════════════════════════════════════════════
#  PUBLICATION-STYLE PLOTTING
# ═══════════════════════════════════════════════════════════════
def _style():
    import matplotlib.pyplot as plt
    plt.rcParams.update({
        'font.family': 'sans-serif',
        'font.sans-serif': ['Helvetica', 'Arial', 'DejaVu Sans'],
        'font.size': 8.5,
        'axes.linewidth': 0.6,
        'axes.labelsize': 9,
        'axes.titlesize': 9.5,
        'axes.titleweight': 'bold',
        'xtick.major.width': 0.5, 'ytick.major.width': 0.5,
        'xtick.major.size': 3,    'ytick.major.size': 3,
        'xtick.labelsize': 7.5,   'ytick.labelsize': 7.5,
        'legend.fontsize': 7,     'legend.frameon': False,
        'figure.facecolor': 'white',
        'axes.facecolor': 'white',
        'axes.spines.top': False,
        'axes.spines.right': False,
        'lines.linewidth': 1.1,
    })

PSTYLE = {
    'single_pulse': dict(c='#C0392B', lab='Single Pulse'),
    'pulsed':       dict(c='#2471A3', lab='Pulsed'),
    'continuous':   dict(c='#17A589', lab='Continuous'),
}

CH_STYLE = {
    'ipiezo1': dict(c='#E74C3C', lab='Piezo1'),
    'ipiezo2': dict(c='#F39C12', lab='Piezo2'),
    'itrpv4':  dict(c='#27AE60', lab='TRPV4'),
    'itrpa1':  dict(c='#2980B9', lab='TRPA1'),
}

# channel key helpers — handles both 13/14-col and 18-col naming
def _ch_keys_dend(d):
    """Return list of (key, style) for dendrite channels present in d."""
    out = []
    for base, sty in CH_STYLE.items():
        for k in [base + '_d', base]:          # try _d suffix first
            if k in d and np.any(d[k] != 0):
                out.append((k, sty)); break
    return out

def _ch_keys_soma(d):
    """Return list of (key, style) for soma channels present in d."""
    out = []
    for base, sty in CH_STYLE.items():
        k = base + '_s'
        if k in d and np.any(d[k] != 0):
            out.append((k, sty))
    return out

def _shade_fus(ax, d, color='#000000', alpha=0.04):
    """Shade FUS-on regions."""
    P = d['P']; t = d['t']
    inp = False
    for i in range(len(t)):
        if P[i] > 0 and not inp:
            inp = True; t0 = t[i]
        elif P[i] == 0 and inp:
            inp = False
            ax.axvspan(t0, t[i-1], color=color, alpha=alpha, zorder=0)
    if inp:
        ax.axvspan(t0, t[-1], color=color, alpha=alpha, zorder=0)


def plot_overview(cell, dd):
    """Multi-panel overview: all protocols overlaid."""
    import matplotlib.pyplot as plt
    _style()
    s = ca_s()
    protos = [(k, dd[k]) for k in ['single_pulse','pulsed','continuous'] if dd.get(k)]
    if not protos:
        return

    has_soma = any('V_soma' in d for _,d in protos)
    nrows = 4  # P, Tension, V, Ca

    fig, axes = plt.subplots(nrows, 1, figsize=(7, 1.8*nrows), sharex=True,
                              gridspec_kw={'hspace': 0.06})

    row = 0
    # ── Pressure ──
    ax = axes[row]; row += 1
    for k,d in protos:
        ps = PSTYLE[k]
        ax.plot(d['t'], d['P']/1e6, color=ps['c'], label=ps['lab'])
    ax.set_ylabel('P (MPa)')
    ax.legend(loc='upper right', ncol=3)

    # ── Tension ──
    ax = axes[row]; row += 1
    for k,d in protos:
        ax.plot(d['t'], d['Tension'], color=PSTYLE[k]['c'])
    ax.set_ylabel('T (mN/m)')

    # ── Voltage ──
    ax = axes[row]; row += 1
    for k,d in protos:
        ps = PSTYLE[k]
        ax.plot(d['t'], d['V_dend'], color=ps['c'], label=f'{ps["lab"]} dend')
        if has_soma and 'V_soma' in d:
            ax.plot(d['t'], d['V_soma'], color=ps['c'], ls='--', alpha=0.5, lw=0.8,
                    label=f'{ps["lab"]} soma')
    ax.set_ylabel('V (mV)')
    ax.legend(loc='upper right', ncol=3, fontsize=6)

    # ── Calcium ──
    ax = axes[row]; row += 1
    for k,d in protos:
        ps = PSTYLE[k]
        ax.plot(d['t'], d['Ca_dend']*s, color=ps['c'], label=f'{ps["lab"]} dend')
        if has_soma and 'Ca_soma' in d:
            ax.plot(d['t'], d['Ca_soma']*s, color=ps['c'], ls='--', alpha=0.5, lw=0.8,
                    label=f'{ps["lab"]} soma')
    ax.set_ylabel(f'[Ca]$_i$ ({CA_UNIT})')
    ax.legend(loc='upper right', ncol=3, fontsize=6)

    axes[-1].set_xlabel('Time (ms)')

    # shade FUS regions on all panels
    for ax in axes:
        _shade_fus(ax, protos[0][1])

    fig.align_ylabels(axes)
    fig.suptitle(cell, fontsize=11, fontweight='bold', y=0.995)

    _save(fig, f'{cell}_overview')


def plot_per_protocol(cell, dd):
    """One detailed figure per protocol."""
    import matplotlib.pyplot as plt
    _style()
    s = ca_s()

    for proto in ['single_pulse','pulsed','continuous']:
        d = dd.get(proto)
        if d is None:
            continue

        has_soma = 'V_soma' in d
        nrows = 3  # P+Tension, V, Ca

        fig, axes = plt.subplots(nrows, 1, figsize=(6.5, 1.9*nrows), sharex=True,
                                  gridspec_kw={'hspace': 0.06})
        ps = PSTYLE[proto]
        row = 0

        # P + Tension overlay
        ax = axes[row]; row += 1
        ax.fill_between(d['t'], 0, d['P']/1e6, color=ps['c'], alpha=0.12, zorder=1)
        ax.plot(d['t'], d['P']/1e6, color=ps['c'], lw=0.7, zorder=2)
        ax.set_ylabel('P (MPa)', color=ps['c'])
        ax.tick_params(axis='y', colors=ps['c'])
        ax2 = ax.twinx()
        ax2.plot(d['t'], d['Tension'], color='#D4AC0D', lw=0.9)
        ax2.set_ylabel('T (mN/m)', color='#D4AC0D')
        ax2.tick_params(axis='y', colors='#D4AC0D')
        ax2.spines['right'].set_visible(True)
        ax2.spines['right'].set_color('#D4AC0D')
        ax2.spines['right'].set_linewidth(0.5)

        # Voltage
        ax = axes[row]; row += 1
        ax.plot(d['t'], d['V_dend'], color=ps['c'], label='Dendrite')
        if has_soma:
            ax.plot(d['t'], d['V_soma'], color='#7F8C8D', ls='--', lw=0.8, label='Soma')
        ax.set_ylabel('V (mV)')
        ax.legend(loc='upper right')
        _shade_fus(ax, d, ps['c'])

        # Calcium
        ax = axes[row]; row += 1
        ax.plot(d['t'], d['Ca_dend']*s, color=ps['c'], label='Dendrite')
        if 'Ca_soma' in d:
            ax.plot(d['t'], d['Ca_soma']*s, color='#7F8C8D', ls='--', lw=0.8, label='Soma')
        ax.set_ylabel(f'[Ca]$_i$ ({CA_UNIT})')
        ax.legend(loc='upper right')
        _shade_fus(ax, d, ps['c'])

        axes[-1].set_xlabel('Time (ms)')
        fig.align_ylabels(axes)
        fig.suptitle(f'{cell} — {ps["lab"]}', fontsize=10, fontweight='bold', y=0.995)
        _save(fig, f'{cell}_{proto}')


def plot_channels(cell, dd):
    """Dedicated mechanosensitive channel figures — one per protocol.
    Each figure has one row per channel (Piezo1, Piezo2, TRPV4, TRPA1),
    showing dendrite (solid) and soma (dashed).
    """
    import matplotlib.pyplot as plt
    _style()

    for proto in ['single_pulse','pulsed','continuous']:
        d = dd.get(proto)
        if d is None:
            continue

        ps = PSTYLE[proto]

        # Determine which channels have data
        ch_bases = ['ipiezo1','ipiezo2','itrpv4','itrpa1']
        active = []
        for base in ch_bases:
            for suffix in ['_d', '_s', '']:
                k = base + suffix
                if k in d and np.any(d[k] != 0):
                    active.append(base); break

        if not active:
            continue

        nrows = len(active)
        fig, axes = plt.subplots(nrows, 1, figsize=(7, 2.0*nrows), sharex=True,
                                  gridspec_kw={'hspace': 0.08})
        if nrows == 1:
            axes = [axes]

        for row, base in enumerate(active):
            ax = axes[row]
            sty = CH_STYLE[base]
            ax.set_ylabel(f'{sty["lab"]}\n(mA/cm²)', fontsize=8)

            # dendrite
            for suffix in ['_d', '']:
                k = base + suffix
                if k in d:
                    ax.plot(d['t'], d[k], color=ps['c'], label='Dendrite')
                    break

            # soma
            k = base + '_s'
            if k in d and np.any(d[k] != 0):
                ax.plot(d['t'], d[k], color='#7F8C8D', ls='--', lw=0.9,
                        label='Soma')

            _shade_fus(ax, d, ps['c'], alpha=0.04)
            ax.legend(loc='upper right', fontsize=6.5)

        axes[-1].set_xlabel('Time (ms)')
        fig.align_ylabels(axes)
        fig.suptitle(f'{cell} — {ps["lab"]} — Mechanosensitive Channels',
                     fontsize=10, fontweight='bold', y=0.995)
        _save(fig, f'{cell}_{proto}_channels')


def plot_dendrite_vs_soma(cell, dd):
    """Direct dendrite vs soma comparison for V and Ca."""
    import matplotlib.pyplot as plt
    _style()
    s = ca_s()

    protos = [(k, dd[k]) for k in ['single_pulse','pulsed','continuous']
              if dd.get(k) and 'V_soma' in dd[k]]
    if not protos:
        return

    fig, axes = plt.subplots(2, len(protos), figsize=(4.5*len(protos), 5),
                              sharex='col', gridspec_kw={'hspace': 0.08})
    if len(protos) == 1:
        axes = axes.reshape(-1, 1)

    for col, (k, d) in enumerate(protos):
        ps = PSTYLE[k]
        # Voltage
        ax = axes[0, col]
        ax.plot(d['t'], d['V_dend'], color=ps['c'], label='Dendrite')
        ax.plot(d['t'], d['V_soma'], color='#7F8C8D', ls='--', lw=0.8, label='Soma')
        ax.set_title(ps['lab'])
        _shade_fus(ax, d, ps['c'])
        ax.set_ylabel('V (mV)')
        ax.legend(loc='upper right', fontsize=6)

        # Calcium
        ax = axes[1, col]
        ax.plot(d['t'], d['Ca_dend']*s, color=ps['c'], label='Dendrite')
        ax.plot(d['t'], d['Ca_soma']*s, color='#7F8C8D', ls='--', lw=0.8, label='Soma')
        ax.set_xlabel('Time (ms)')
        _shade_fus(ax, d, ps['c'])
        ax.set_ylabel(f'[Ca]$_i$ ({CA_UNIT})')
        ax.legend(loc='upper right', fontsize=6)

    fig.suptitle(f'{cell} — Dendrite vs Soma', fontsize=10, fontweight='bold')
    fig.tight_layout(rect=[0,0,1,0.95])
    _save(fig, f'{cell}_dend_vs_soma')


def plot_comparison(all_results):
    """Cross-cell comparison: V, Ca, and channels for each protocol."""
    import matplotlib.pyplot as plt
    if len(all_results) < 2:
        return
    _style()
    s = ca_s()
    # One distinct color per cell
    CELL_COLORS = ['#C0392B','#2471A3','#17A589','#8E44AD','#D35400','#2C3E50']

    # ── 1. V and Ca comparison: one figure per protocol ──
    for proto in ['single_pulse','pulsed','continuous']:
        ps = PSTYLE[proto]
        # Check if any cell has this protocol
        cells_with = [(nm, dd, ss) for nm, dd, ss in all_results if dd.get(proto)]
        if len(cells_with) < 2:
            continue

        has_soma = any('V_soma' in dd[proto] for _,dd,_ in cells_with)
        nrows = 2  # V, Ca
        fig, axes = plt.subplots(nrows, 1, figsize=(7, 2.2*nrows), sharex=True,
                                  gridspec_kw={'hspace': 0.06})

        for ci, (nm, dd, _) in enumerate(cells_with):
            d = dd[proto]
            cc = CELL_COLORS[ci % len(CELL_COLORS)]

            # Voltage
            axes[0].plot(d['t'], d['V_dend'], color=cc, label=f'{nm} dend')
            if has_soma and 'V_soma' in d:
                axes[0].plot(d['t'], d['V_soma'], color=cc, ls='--', alpha=0.5,
                             lw=0.8, label=f'{nm} soma')

            # Calcium
            axes[1].plot(d['t'], d['Ca_dend']*s, color=cc, label=f'{nm} dend')
            if 'Ca_soma' in d:
                axes[1].plot(d['t'], d['Ca_soma']*s, color=cc, ls='--', alpha=0.5,
                             lw=0.8, label=f'{nm} soma')

        axes[0].set_ylabel('V (mV)')
        axes[0].legend(loc='upper right', fontsize=5.5, ncol=len(cells_with))
        _shade_fus(axes[0], cells_with[0][1][proto])

        axes[1].set_ylabel(f'[Ca]$_i$ ({CA_UNIT})')
        axes[1].legend(loc='upper right', fontsize=5.5, ncol=len(cells_with))
        _shade_fus(axes[1], cells_with[0][1][proto])
        axes[1].set_xlabel('Time (ms)')

        fig.align_ylabels(axes)
        fig.suptitle(f'Cross-Cell — {ps["lab"]} — V & Ca',
                     fontsize=10, fontweight='bold', y=0.995)
        _save(fig, f'comparison_{proto}_V_Ca')

    # ── 2. Channel comparison: one figure per protocol ──
    ch_bases = ['ipiezo1','ipiezo2','itrpv4','itrpa1']

    for proto in ['single_pulse','pulsed','continuous']:
        ps = PSTYLE[proto]
        cells_with = [(nm, dd, ss) for nm, dd, ss in all_results if dd.get(proto)]
        if len(cells_with) < 2:
            continue

        # Find active channels across all cells
        active = []
        for base in ch_bases:
            for nm, dd, _ in cells_with:
                d = dd[proto]
                for suffix in ['_d','_s','']:
                    k = base + suffix
                    if k in d and np.any(d[k] != 0):
                        if base not in active:
                            active.append(base)
                        break

        if not active:
            continue

        nrows = len(active)
        fig, axes = plt.subplots(nrows, 1, figsize=(7, 2.0*nrows), sharex=True,
                                  gridspec_kw={'hspace': 0.08})
        if nrows == 1:
            axes = [axes]

        for row, base in enumerate(active):
            ax = axes[row]
            sty = CH_STYLE[base]
            ax.set_ylabel(f'{sty["lab"]}\n(mA/cm²)', fontsize=8)

            for ci, (nm, dd, _) in enumerate(cells_with):
                d = dd[proto]
                cc = CELL_COLORS[ci % len(CELL_COLORS)]

                # dendrite
                for suffix in ['_d','']:
                    k = base + suffix
                    if k in d:
                        ax.plot(d['t'], d[k], color=cc, label=f'{nm} dend')
                        break

                # soma
                k = base + '_s'
                if k in d and np.any(d[k] != 0):
                    ax.plot(d['t'], d[k], color=cc, ls='--', alpha=0.5, lw=0.8,
                            label=f'{nm} soma')

            ax.legend(loc='upper right', fontsize=5, ncol=len(cells_with))
            _shade_fus(ax, cells_with[0][1][proto])

        axes[-1].set_xlabel('Time (ms)')
        fig.align_ylabels(axes)
        fig.suptitle(f'Cross-Cell — {ps["lab"]} — Channels',
                     fontsize=10, fontweight='bold', y=0.995)
        _save(fig, f'comparison_{proto}_channels')

    # ── 3. Summary bar chart: peak Ca and ΔV per cell per protocol ──
    fig, axes = plt.subplots(1, 2, figsize=(10, 4))
    proto_names = ['single_pulse','pulsed','continuous']
    x = np.arange(len(proto_names))
    width = 0.8 / len(all_results)

    for ci, (nm, _, ss) in enumerate(all_results):
        cc = CELL_COLORS[ci % len(CELL_COLORS)]
        ca_peaks = [ss[p]['ca_pk']*s if ss.get(p) else 0 for p in proto_names]
        dv_vals  = [ss[p]['dv'] if ss.get(p) else 0 for p in proto_names]
        offset = (ci - len(all_results)/2 + 0.5) * width

        axes[0].bar(x + offset, ca_peaks, width, color=cc, label=nm, alpha=0.85)
        axes[1].bar(x + offset, dv_vals,  width, color=cc, label=nm, alpha=0.85)

    axes[0].set_ylabel(f'Peak [Ca]$_i$ ({CA_UNIT})')
    axes[0].set_xticks(x)
    axes[0].set_xticklabels([PSTYLE[p]['lab'] for p in proto_names])
    axes[0].legend(fontsize=7)

    axes[1].set_ylabel('ΔV (mV)')
    axes[1].set_xticks(x)
    axes[1].set_xticklabels([PSTYLE[p]['lab'] for p in proto_names])
    axes[1].legend(fontsize=7)

    fig.suptitle('Cross-Cell Summary', fontsize=11, fontweight='bold')
    fig.tight_layout(rect=[0,0,1,0.93])
    _save(fig, 'comparison_summary')


def plot_rested_vs_activated(all_results):
    """Rested vs Activated comparison for each paired cell morphology.
    One figure per protocol: each paired cell gets its own color,
    rested=solid, activated=dashed.
    """
    import matplotlib.pyplot as plt
    if not PAIRS:
        return
    _style()
    s = ca_s()

    res_map = {nm: (dd, ss) for nm, dd, ss in all_results}

    PAIR_COLORS = ['#C0392B', '#2471A3', '#17A589', '#8E44AD', '#D35400']

    for proto in ['single_pulse','pulsed','continuous']:
        ps = PSTYLE[proto]

        # Check at least one pair has data for this protocol
        active_pairs = []
        for rest_nm, act_nm in PAIRS:
            r_dd = res_map.get(rest_nm, (None,None))[0]
            a_dd = res_map.get(act_nm, (None,None))[0]
            if r_dd and r_dd.get(proto) and a_dd and a_dd.get(proto):
                active_pairs.append((rest_nm, act_nm))
        if not active_pairs:
            continue

        # ── V & Ca comparison ──
        has_soma = any('V_soma' in res_map[rn][0][proto] for rn,_ in active_pairs)
        fig, axes = plt.subplots(2, 1, figsize=(7, 5), sharex=True,
                                  gridspec_kw={'hspace': 0.06})

        for pi, (rest_nm, act_nm) in enumerate(active_pairs):
            cc = PAIR_COLORS[pi % len(PAIR_COLORS)]
            rd = res_map[rest_nm][0][proto]
            ad = res_map[act_nm][0][proto]
            # short label: just the cell id
            cid = rest_nm.replace('Rested ','')

            # Voltage
            axes[0].plot(rd['t'], rd['V_dend'], color=cc, ls='-',
                         label=f'{cid} rested')
            axes[0].plot(ad['t'], ad['V_dend'], color=cc, ls='--', alpha=0.7,
                         label=f'{cid} activated')

            # Calcium
            axes[1].plot(rd['t'], rd['Ca_dend']*s, color=cc, ls='-',
                         label=f'{cid} rested')
            axes[1].plot(ad['t'], ad['Ca_dend']*s, color=cc, ls='--', alpha=0.7,
                         label=f'{cid} activated')

        axes[0].set_ylabel('V (mV)')
        axes[0].legend(loc='upper right', fontsize=5.5, ncol=len(active_pairs))
        _shade_fus(axes[0], res_map[active_pairs[0][0]][0][proto])

        axes[1].set_ylabel(f'[Ca]$_i$ ({CA_UNIT})')
        axes[1].legend(loc='upper right', fontsize=5.5, ncol=len(active_pairs))
        _shade_fus(axes[1], res_map[active_pairs[0][0]][0][proto])
        axes[1].set_xlabel('Time (ms)')

        fig.align_ylabels(axes)
        fig.suptitle(f'Rested vs Activated — {ps["lab"]} — V & Ca',
                     fontsize=10, fontweight='bold', y=0.995)
        _save(fig, f'rested_vs_activated_{proto}_V_Ca')

        # ── Channel comparison ──
        ch_bases = ['ipiezo1','ipiezo2','itrpv4','itrpa1']
        active_ch = []
        for base in ch_bases:
            for rn, an in active_pairs:
                for d in [res_map[rn][0][proto], res_map[an][0][proto]]:
                    for suffix in ['_d','_s','']:
                        k = base + suffix
                        if k in d and np.any(d[k] != 0):
                            if base not in active_ch:
                                active_ch.append(base)

        if active_ch:
            nrows = len(active_ch)
            fig, axes = plt.subplots(nrows, 1, figsize=(7, 2.0*nrows), sharex=True,
                                      gridspec_kw={'hspace': 0.08})
            if nrows == 1:
                axes = [axes]

            for row, base in enumerate(active_ch):
                ax = axes[row]
                sty = CH_STYLE[base]
                ax.set_ylabel(f'{sty["lab"]}\n(mA/cm²)', fontsize=8)

                for pi, (rest_nm, act_nm) in enumerate(active_pairs):
                    cc = PAIR_COLORS[pi % len(PAIR_COLORS)]
                    cid = rest_nm.replace('Rested ','')

                    for nm, ls_style, tag in [(rest_nm, '-', 'rested'),
                                               (act_nm, '--', 'activated')]:
                        d = res_map[nm][0][proto]
                        for suffix in ['_d','']:
                            k = base + suffix
                            if k in d:
                                ax.plot(d['t'], d[k], color=cc, ls=ls_style,
                                        alpha=0.7 if ls_style=='--' else 1.0,
                                        label=f'{cid} {tag}')
                                break

                ax.legend(loc='upper right', fontsize=5, ncol=len(active_pairs))
                _shade_fus(ax, res_map[active_pairs[0][0]][0][proto])

            axes[-1].set_xlabel('Time (ms)')
            fig.align_ylabels(axes)
            fig.suptitle(f'Rested vs Activated — {ps["lab"]} — Channels',
                         fontsize=10, fontweight='bold', y=0.995)
            _save(fig, f'rested_vs_activated_{proto}_channels')

    # ── Summary bar chart: rested vs activated ──
    proto_names = ['single_pulse','pulsed','continuous']
    fig, axes = plt.subplots(1, 2, figsize=(12, 5))

    x = np.arange(len(proto_names))
    n_pairs = len(PAIRS)
    width = 0.8 / (n_pairs * 2)

    for pi, (rest_nm, act_nm) in enumerate(PAIRS):
        cc = PAIR_COLORS[pi % len(PAIR_COLORS)]
        cid = rest_nm.replace('Rested ','')

        r_ss = res_map.get(rest_nm, (None,{}))[1] or {}
        a_ss = res_map.get(act_nm, (None,{}))[1] or {}

        r_ca = [r_ss[p]['ca_pk']*s if r_ss.get(p) else 0 for p in proto_names]
        a_ca = [a_ss[p]['ca_pk']*s if a_ss.get(p) else 0 for p in proto_names]
        r_dv = [r_ss[p]['dv'] if r_ss.get(p) else 0 for p in proto_names]
        a_dv = [a_ss[p]['dv'] if a_ss.get(p) else 0 for p in proto_names]

        off_r = (2*pi - n_pairs + 0.5) * width
        off_a = off_r + width

        axes[0].bar(x + off_r, r_ca, width, color=cc, alpha=0.9, label=f'{cid} rested')
        axes[0].bar(x + off_a, a_ca, width, color=cc, alpha=0.45,
                    label=f'{cid} activated', hatch='//')
        axes[1].bar(x + off_r, r_dv, width, color=cc, alpha=0.9, label=f'{cid} rested')
        axes[1].bar(x + off_a, a_dv, width, color=cc, alpha=0.45,
                    label=f'{cid} activated', hatch='//')

    axes[0].set_ylabel(f'Peak [Ca]$_i$ ({CA_UNIT})')
    axes[0].set_xticks(x)
    axes[0].set_xticklabels([PSTYLE[p]['lab'] for p in proto_names])
    axes[0].legend(fontsize=6, ncol=2)

    axes[1].set_ylabel('ΔV (mV)')
    axes[1].set_xticks(x)
    axes[1].set_xticklabels([PSTYLE[p]['lab'] for p in proto_names])
    axes[1].legend(fontsize=6, ncol=2)

    fig.suptitle('Rested vs Activated — Summary', fontsize=11, fontweight='bold')
    fig.tight_layout(rect=[0,0,1,0.93])
    _save(fig, 'rested_vs_activated_summary')


def plot_nature_summary(all_results):
    """Publication-quality summary figure for Nature.

    Layout (2 rows × 3 cols):
      A  Representative V traces (pulsed)    |  B  Representative Ca traces (pulsed)
      C  Peak [Ca]i bar+scatter by protocol  |  D  ΔV bar+scatter  |  E  Channel contributions
    """
    import matplotlib.pyplot as plt
    import matplotlib.gridspec as gridspec

    if not GROUPS:
        return

    res_map = {nm: (dd, ss) for nm, dd, ss in all_results}
    s = ca_s()

    # ── Identify rested / activated cells ──
    r_cells = [nm for nm in GROUPS.get("Rested", []) if nm in res_map]
    a_cells = [nm for nm in GROUPS.get("Activated", []) if nm in res_map]
    if not r_cells or not a_cells:
        return

    # ── Nature style ──
    plt.rcParams.update({
        'font.family': 'sans-serif',
        'font.sans-serif': ['Helvetica', 'Arial', 'DejaVu Sans'],
        'font.size': 7,
        'axes.linewidth': 0.5,
        'axes.labelsize': 7.5,
        'axes.titlesize': 8,
        'axes.spines.top': False,
        'axes.spines.right': False,
        'xtick.major.width': 0.4, 'ytick.major.width': 0.4,
        'xtick.major.size': 2.5,  'ytick.major.size': 2.5,
        'xtick.labelsize': 6.5,   'ytick.labelsize': 6.5,
        'legend.fontsize': 6,     'legend.frameon': False,
        'figure.facecolor': 'white',
        'axes.facecolor': 'white',
        'lines.linewidth': 0.9,
    })

    COL_R = '#3274A1'   # rested — steel blue
    COL_A = '#E1812C'   # activated — burnt orange
    COL_R_LIGHT = '#A8CBE0'
    COL_A_LIGHT = '#F4C9A0'

    # ── Build figure with custom gridspec ──
    fig = plt.figure(figsize=(7.08, 5.5))  # 180mm = 7.08 inch (Nature full width)
    gs = gridspec.GridSpec(2, 6, figure=fig, hspace=0.45, wspace=0.7,
                           height_ratios=[1, 1.1])

    ax_a = fig.add_subplot(gs[0, 0:3])   # A: V traces
    ax_b = fig.add_subplot(gs[0, 3:6])   # B: Ca traces
    ax_c = fig.add_subplot(gs[1, 0:2])   # C: Peak Ca bars
    ax_d = fig.add_subplot(gs[1, 2:4])   # D: ΔV bars
    ax_e = fig.add_subplot(gs[1, 4:6])   # E: Channel breakdown

    # ── Helper: panel label ──
    def panel_label(ax, letter):
        ax.text(-0.12, 1.08, letter, transform=ax.transAxes,
                fontsize=11, fontweight='bold', va='top', ha='right')

    # ── Helper: shade FUS on an axis ──
    def shade(ax, d):
        P = d['P']; t = d['t']
        inp = False
        for i in range(len(t)):
            if P[i] > 0 and not inp:
                inp = True; t0 = t[i]
            elif P[i] == 0 and inp:
                inp = False
                ax.axvspan(t0, t[i-1], color='#EDEDED', zorder=0, lw=0)
        if inp:
            ax.axvspan(t0, t[-1], color='#EDEDED', zorder=0, lw=0)

    # ═══════════════════════════════════════════
    #  Panel A — Representative V traces (pulsed)
    # ═══════════════════════════════════════════
    panel_label(ax_a, 'A')
    proto = 'pulsed'
    ref_d = None
    for nm in r_cells:
        d = res_map[nm][0].get(proto)
        if d is None: continue
        if ref_d is None: ref_d = d
        ax_a.plot(d['t'], d['V_dend'], color=COL_R_LIGHT, lw=0.5, alpha=0.6)
    for nm in a_cells:
        d = res_map[nm][0].get(proto)
        if d is None: continue
        ax_a.plot(d['t'], d['V_dend'], color=COL_A_LIGHT, lw=0.5, alpha=0.6)

    # Mean traces
    r_v = [res_map[nm][0][proto]['V_dend'] for nm in r_cells if res_map[nm][0].get(proto)]
    a_v = [res_map[nm][0][proto]['V_dend'] for nm in a_cells if res_map[nm][0].get(proto)]
    t_ref = res_map[r_cells[0]][0][proto]['t']
    if r_v:
        mn = np.mean(r_v, axis=0)
        ax_a.plot(t_ref, mn, color=COL_R, lw=1.3, label='Rested (mean)')
    if a_v:
        t_a = res_map[a_cells[0]][0][proto]['t']
        mn = np.mean(a_v, axis=0)
        ax_a.plot(t_a, mn, color=COL_A, lw=1.3, label='Activated (mean)')

    if ref_d: shade(ax_a, ref_d)
    ax_a.set_ylabel('V$_{dend}$ (mV)')
    ax_a.set_xlabel('Time (ms)')
    ax_a.set_title('Pulsed FUS — Membrane Potential')
    ax_a.legend(loc='upper right', fontsize=5.5)

    # ═══════════════════════════════════════════
    #  Panel B — Representative Ca traces (pulsed)
    # ═══════════════════════════════════════════
    panel_label(ax_b, 'B')
    for nm in r_cells:
        d = res_map[nm][0].get(proto)
        if d is None: continue
        ax_b.plot(d['t'], d['Ca_dend']*s, color=COL_R_LIGHT, lw=0.5, alpha=0.6)
    for nm in a_cells:
        d = res_map[nm][0].get(proto)
        if d is None: continue
        ax_b.plot(d['t'], d['Ca_dend']*s, color=COL_A_LIGHT, lw=0.5, alpha=0.6)

    r_ca = [res_map[nm][0][proto]['Ca_dend']*s for nm in r_cells if res_map[nm][0].get(proto)]
    a_ca = [res_map[nm][0][proto]['Ca_dend']*s for nm in a_cells if res_map[nm][0].get(proto)]
    if r_ca:
        ax_b.plot(t_ref, np.mean(r_ca, axis=0), color=COL_R, lw=1.3, label='Rested')
    if a_ca:
        t_a = res_map[a_cells[0]][0][proto]['t']
        ax_b.plot(t_a, np.mean(a_ca, axis=0), color=COL_A, lw=1.3, label='Activated')

    if ref_d: shade(ax_b, ref_d)
    ax_b.set_ylabel(f'[Ca$^{{2+}}$]$_i$ ({CA_UNIT})')
    ax_b.set_xlabel('Time (ms)')
    ax_b.set_title('Pulsed FUS — Intracellular Ca$^{2+}$')
    ax_b.legend(loc='upper right', fontsize=5.5)

    # ═══════════════════════════════════════════
    #  Panel C — Peak [Ca]i bar + scatter
    # ═══════════════════════════════════════════
    panel_label(ax_c, 'C')
    proto_names = ['single_pulse', 'pulsed', 'continuous']
    proto_labels = ['Single\nPulse', 'Pulsed', 'Contin-\nuous']
    x = np.arange(len(proto_names))
    width = 0.32

    r_peaks = {p: [] for p in proto_names}
    a_peaks = {p: [] for p in proto_names}
    for nm in r_cells:
        for p in proto_names:
            st = res_map[nm][1].get(p)
            if st: r_peaks[p].append(st['ca_pk'] * s)
    for nm in a_cells:
        for p in proto_names:
            st = res_map[nm][1].get(p)
            if st: a_peaks[p].append(st['ca_pk'] * s)

    r_mean = [np.mean(r_peaks[p]) if r_peaks[p] else 0 for p in proto_names]
    a_mean = [np.mean(a_peaks[p]) if a_peaks[p] else 0 for p in proto_names]
    r_sem  = [np.std(r_peaks[p])/np.sqrt(len(r_peaks[p])) if len(r_peaks[p])>1 else 0 for p in proto_names]
    a_sem  = [np.std(a_peaks[p])/np.sqrt(len(a_peaks[p])) if len(a_peaks[p])>1 else 0 for p in proto_names]

    ax_c.bar(x - width/2, r_mean, width, color=COL_R, alpha=0.7, label='Rested',
             yerr=r_sem, capsize=2, error_kw={'lw': 0.6})
    ax_c.bar(x + width/2, a_mean, width, color=COL_A, alpha=0.7, label='Activated',
             yerr=a_sem, capsize=2, error_kw={'lw': 0.6})

    # Individual data points
    rng = np.random.default_rng(42)
    for i, p in enumerate(proto_names):
        jitter = rng.uniform(-0.06, 0.06, len(r_peaks[p]))
        ax_c.scatter(np.full(len(r_peaks[p]), i - width/2) + jitter,
                     r_peaks[p], color='white', edgecolor=COL_R,
                     s=14, lw=0.5, zorder=5)
        jitter = rng.uniform(-0.06, 0.06, len(a_peaks[p]))
        ax_c.scatter(np.full(len(a_peaks[p]), i + width/2) + jitter,
                     a_peaks[p], color='white', edgecolor=COL_A,
                     s=14, lw=0.5, zorder=5)

    ax_c.set_xticks(x)
    ax_c.set_xticklabels(proto_labels)
    ax_c.set_ylabel(f'Peak [Ca$^{{2+}}$]$_i$ ({CA_UNIT})')
    ax_c.legend(fontsize=5.5, loc='upper left')

    # ═══════════════════════════════════════════
    #  Panel D — ΔV bar + scatter
    # ═══════════════════════════════════════════
    panel_label(ax_d, 'D')
    r_dv = {p: [] for p in proto_names}
    a_dv = {p: [] for p in proto_names}
    for nm in r_cells:
        for p in proto_names:
            st = res_map[nm][1].get(p)
            if st: r_dv[p].append(st['dv'])
    for nm in a_cells:
        for p in proto_names:
            st = res_map[nm][1].get(p)
            if st: a_dv[p].append(st['dv'])

    r_mean_v = [np.mean(r_dv[p]) if r_dv[p] else 0 for p in proto_names]
    a_mean_v = [np.mean(a_dv[p]) if a_dv[p] else 0 for p in proto_names]
    r_sem_v  = [np.std(r_dv[p])/np.sqrt(len(r_dv[p])) if len(r_dv[p])>1 else 0 for p in proto_names]
    a_sem_v  = [np.std(a_dv[p])/np.sqrt(len(a_dv[p])) if len(a_dv[p])>1 else 0 for p in proto_names]

    ax_d.bar(x - width/2, r_mean_v, width, color=COL_R, alpha=0.7, label='Rested',
             yerr=r_sem_v, capsize=2, error_kw={'lw': 0.6})
    ax_d.bar(x + width/2, a_mean_v, width, color=COL_A, alpha=0.7, label='Activated',
             yerr=a_sem_v, capsize=2, error_kw={'lw': 0.6})

    for i, p in enumerate(proto_names):
        jitter = rng.uniform(-0.06, 0.06, len(r_dv[p]))
        ax_d.scatter(np.full(len(r_dv[p]), i - width/2) + jitter,
                     r_dv[p], color='white', edgecolor=COL_R,
                     s=14, lw=0.5, zorder=5)
        jitter = rng.uniform(-0.06, 0.06, len(a_dv[p]))
        ax_d.scatter(np.full(len(a_dv[p]), i + width/2) + jitter,
                     a_dv[p], color='white', edgecolor=COL_A,
                     s=14, lw=0.5, zorder=5)

    ax_d.set_xticks(x)
    ax_d.set_xticklabels(proto_labels)
    ax_d.set_ylabel('ΔV$_{dend}$ (mV)')
    ax_d.legend(fontsize=5.5, loc='upper left')

    # ═══════════════════════════════════════════
    #  Panel E — Channel contributions (pulsed, dendrite)
    # ═══════════════════════════════════════════
    panel_label(ax_e, 'E')
    ch_bases = ['ipiezo1', 'ipiezo2', 'itrpv4', 'itrpa1']
    ch_labels = ['Piezo1', 'Piezo2', 'TRPV4', 'TRPA1']
    ch_colors = ['#E74C3C', '#F39C12', '#27AE60', '#2980B9']

    def get_peak_currents(cell_list, proto_key):
        peaks = {ch: [] for ch in ch_bases}
        for nm in cell_list:
            d = res_map[nm][0].get(proto_key)
            if d is None: continue
            for ch in ch_bases:
                for suffix in ['_d', '']:
                    k = ch + suffix
                    if k in d:
                        peaks[ch].append(np.min(d[k]))  # min because inward = negative
                        break
        return peaks

    r_ch = get_peak_currents(r_cells, 'pulsed')
    a_ch = get_peak_currents(a_cells, 'pulsed')

    x_ch = np.arange(len(ch_bases))
    w_ch = 0.32

    r_ch_mean = [np.mean(np.abs(r_ch[ch])) if r_ch[ch] else 0 for ch in ch_bases]
    a_ch_mean = [np.mean(np.abs(a_ch[ch])) if a_ch[ch] else 0 for ch in ch_bases]
    r_ch_sem  = [np.std(np.abs(r_ch[ch]))/np.sqrt(len(r_ch[ch])) if len(r_ch[ch])>1 else 0 for ch in ch_bases]
    a_ch_sem  = [np.std(np.abs(a_ch[ch]))/np.sqrt(len(a_ch[ch])) if len(a_ch[ch])>1 else 0 for ch in ch_bases]

    bars_r = ax_e.bar(x_ch - w_ch/2, r_ch_mean, w_ch, color=COL_R, alpha=0.7,
                      label='Rested', yerr=r_ch_sem, capsize=2, error_kw={'lw': 0.6})
    bars_a = ax_e.bar(x_ch + w_ch/2, a_ch_mean, w_ch, color=COL_A, alpha=0.7,
                      label='Activated', yerr=a_ch_sem, capsize=2, error_kw={'lw': 0.6})

    # Color the bar edges by channel identity
    for i, (br, ba) in enumerate(zip(bars_r, bars_a)):
        br.set_edgecolor(ch_colors[i]); br.set_linewidth(0.8)
        ba.set_edgecolor(ch_colors[i]); ba.set_linewidth(0.8)

    # Individual points
    for i, ch in enumerate(ch_bases):
        vals_r = np.abs(r_ch[ch]) if r_ch[ch] else []
        vals_a = np.abs(a_ch[ch]) if a_ch[ch] else []
        if len(vals_r):
            jitter = rng.uniform(-0.06, 0.06, len(vals_r))
            ax_e.scatter(np.full(len(vals_r), i - w_ch/2) + jitter,
                         vals_r, color='white', edgecolor=COL_R, s=14, lw=0.5, zorder=5)
        if len(vals_a):
            jitter = rng.uniform(-0.06, 0.06, len(vals_a))
            ax_e.scatter(np.full(len(vals_a), i + w_ch/2) + jitter,
                         vals_a, color='white', edgecolor=COL_A, s=14, lw=0.5, zorder=5)

    ax_e.set_xticks(x_ch)
    ax_e.set_xticklabels(ch_labels)
    ax_e.set_ylabel('|I$_{peak}$| (mA/cm²)')
    ax_e.set_title('Channel contributions (pulsed)')
    ax_e.legend(fontsize=5.5, loc='upper right')

    # ── Finalize ──
    fig.suptitle('FUS Neuromodulation — Rested vs Activated Microglia',
                 fontsize=9, fontweight='bold', y=0.98)

    _save(fig, 'Figure_nature_summary')
    print('    ★ Nature summary figure saved')


def _save(fig, name):
    import matplotlib.pyplot as plt
    if SAVE_FIGURES:
        os.makedirs(OUTPUT_DIR, exist_ok=True)
        p = os.path.join(OUTPUT_DIR, f'{name.replace(" ","_")}.png')
        fig.savefig(p, dpi=DPI, bbox_inches='tight')
        print(f'    → {p}')
    if SHOW_FIGURES:
        plt.show()
    plt.close(fig)

# ═══════════════════════════════════════════════════════════════
#  REPORTING
# ═══════════════════════════════════════════════════════════════
def print_summary(name, stats):
    s = ca_s(); u = CA_UNIT
    print(f"\n{'─'*62}")
    print(f"  {name}")
    print(f"{'─'*62}")
    print(f"  {'':26s} {'Single':>9s} {'Pulsed':>9s} {'Contin':>9s}")
    sp,pu,cw = stats.get('single_pulse'), stats.get('pulsed'), stats.get('continuous')

    def v(st,key,mul=1):
        if st is None: return '—'
        val = st.get(key)
        return '—' if val is None else f'{val*mul:.1f}'

    for label,key,mul in [
        (f'Ca baseline ({u})','ca_bl',s), (f'Ca peak ({u})','ca_pk',s),
        ('Peak time (ms)','t_pk',1), (f'Ca post ({u})','ca_post',s),
        ('V baseline (mV)','v_bl',1), ('ΔV (mV)','dv',1),
        ('FUS start (ms)','fus0',1), ('FUS end (ms)','fus1',1),
        ('N pulses','n_pulses',1),
    ]:
        print(f"  {label:26s} {v(sp,key,mul):>9s} {v(pu,key,mul):>9s} {v(cw,key,mul):>9s}")

    for pn,st in [('single_pulse',sp),('pulsed',pu),('continuous',cw)]:
        if st and st.get('gate') is not None:
            tag = '✓ PASS' if st['gate'] else '✗ LEAK'
            print(f"  Gate [{pn:13s}]: {tag}")

    if pu and pu['n_pulses'] > 0:
        print(f"\n  Pulses ({pu['n_pulses']}):")
        for i,p in enumerate(pu['pulses']):
            print(f"    #{i+1}  t={p['t0']:.0f}–{p['t1']:.0f} ms  "
                  f"Ca_pk={p['ca_pk']*s:.1f} {u}  V_pk={p['v_pk']:.1f} mV")


def export_csv(all_results):
    os.makedirs(OUTPUT_DIR, exist_ok=True)
    s = ca_s()
    p = os.path.join(OUTPUT_DIR, 'FUS_summary.csv')
    with open(p, 'w') as f:
        f.write(f'Cell,Protocol,Ca_baseline_{CA_UNIT},Ca_peak_{CA_UNIT},'
                f'Peak_time_ms,Ca_post_{CA_UNIT},'
                f'V_baseline_mV,dV_mV,FUS_start,FUS_end,N_pulses,Gate\n')
        for name,_,stats in all_results:
            for proto in ['single_pulse','pulsed','continuous']:
                st = stats.get(proto)
                if not st: continue
                g = 'PASS' if st.get('gate') else ('LEAK' if st.get('gate') is False else '')
                f.write(f'{name},{proto},{st["ca_bl"]*s:.3f},{st["ca_pk"]*s:.3f},'
                        f'{st["t_pk"]:.1f},{st["ca_post"]*s:.3f},'
                        f'{st["v_bl"]:.1f},{st["dv"]:.1f},'
                        f'{st.get("fus0","")},{st.get("fus1","")},{st["n_pulses"]},{g}\n')
    print(f'\n  CSV → {p}')


# ═══════════════════════════════════════════════════════════════
#  MAIN
# ═══════════════════════════════════════════════════════════════
def main():
    print('╔══════════════════════════════════════════════════╗')
    print('║          FUS v2 Simulation Analyzer              ║')
    print('╚══════════════════════════════════════════════════╝')

    all_results = []
    for cell, files in CELL_FILES.items():
        print(f'\n── {cell} ──')
        dd, ss = {}, {}
        for proto in ['single_pulse','pulsed','continuous']:
            fp = files.get(proto)
            if not fp:
                continue
            if not os.path.exists(fp):
                print(f'  {proto:15s} NOT FOUND: {fp}')
                continue
            d = parse_file(fp)
            if d is None:
                print(f'  {proto:15s} empty')
                continue
            print(f'  {proto:15s} {len(d["t"])} pts, {len(d)} cols')
            dd[proto] = d
            ss[proto] = analyze(d)

        if dd:
            print_summary(cell, ss)
            print(f'\n  Generating figures...')
            plot_overview(cell, dd)
            plot_per_protocol(cell, dd)
            plot_channels(cell, dd)
            plot_dendrite_vs_soma(cell, dd)
            all_results.append((cell, dd, ss))

    if len(all_results) > 1:
        plot_comparison(all_results)
        plot_rested_vs_activated(all_results)
        plot_nature_summary(all_results)
    if all_results:
        export_csv(all_results)

    print(f'\nDone. Output → {os.path.abspath(OUTPUT_DIR)}/')


if __name__ == '__main__':
    main()
