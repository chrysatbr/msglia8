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
#  CONFIGURE FILES — one entry per cell type
# ═══════════════════════════════════════════════════════════════
CELL_FILES = {
    "Microglia": {
        "single_pulse": r"C:/Users/xrysa/msglia5/Text results/FUS_single_pulse.txt",
        "pulsed":       r"C:/Users/xrysa/msglia5/Text results/FUS_pulsed.txt",
        "continuous":   r"C:/Users/xrysa/msglia5/Text results/FUS_continuous.txt",
    },
    # "Astrocyte": {
    #     "single_pulse": r"C:\path\to\FUS_single_pulse.txt",
    #     "pulsed":       None,
    #     "continuous":   r"C:\path\to\FUS_continuous.txt",
    # },
}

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
    """Cross-cell Ca comparison."""
    import matplotlib.pyplot as plt
    if len(all_results) < 2:
        return
    _style()
    s = ca_s()
    colors = ['#C0392B','#2471A3','#17A589','#8E44AD','#D35400','#2C3E50','#16A085','#E74C3C']

    fig, axes = plt.subplots(1, 3, figsize=(12, 3.5), sharey=True)
    for col, proto in enumerate(['single_pulse','pulsed','continuous']):
        ax = axes[col]
        ax.set_title(PSTYLE[proto]['lab'])
        for i, (name, dd, _) in enumerate(all_results):
            d = dd.get(proto)
            if d:
                ax.plot(d['t'], d['Ca_dend']*s, color=colors[i%len(colors)], label=name)
        ax.legend(fontsize=6.5)
        ax.set_xlabel('Time (ms)')
    axes[0].set_ylabel(f'[Ca]$_i$ ({CA_UNIT})')
    fig.suptitle('Cross-Cell Comparison', fontsize=11, fontweight='bold')
    fig.tight_layout(rect=[0,0,1,0.93])
    _save(fig, 'comparison_Ca')


def _save(fig, name):
    import matplotlib.pyplot as plt
    if SAVE_FIGURES:
        os.makedirs(OUTPUT_DIR, exist_ok=True)
        p = os.path.join(OUTPUT_DIR, f'{name.replace(" ","_")}.png')
        fig.savefig(p, dpi=DPI, bbox_inches='tight')
        print(f'    → {p}')
    if SHOW_FIGURES:
        plt.show()
    else:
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
    if all_results:
        export_csv(all_results)

    print(f'\nDone. Output → {os.path.abspath(OUTPUT_DIR)}/')


if __name__ == '__main__':
    main()
