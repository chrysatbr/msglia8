# =============================================================================
#  fus_plot.py
#  Standalone matplotlib viewer for the FUS result files written by
#  SimFUSSinglePulse / SimFUSPulsed / SimFUSContinuous (tab-separated txt).
#
#  Launched by the FUS sims as a SEPARATE Python process (same pattern as the
#  User simulation template), so the window does not block NEURON's GUI:
#      python.exe  fus_plot.py  <results.txt>  [<out.png>]
#
#  If <out.png> is given, the figure is saved there instead of being shown.
#  Columns are taken from the header line, so older files with fewer columns
#  (no TRPC columns, no soma tension) are plotted too; missing curves are skipped.
# =============================================================================

import sys
import os

import numpy as np

if len(sys.argv) > 2:
    import matplotlib
    matplotlib.use('Agg')
import matplotlib.pyplot as plt

BG, PANEL, GRID, TEXT, SPINE = '#1C1C2E', '#1C1C2E', '#33334D', '#CCCCCC', '#444466'
COL = {'P': '#F5C542', 'T': '#FF6B6B', 'dend': '#4FC3F7', 'soma': '#81C784',
       'piezo1': '#4FC3F7', 'piezo2': '#FF8A65', 'trpv4': '#81C784', 'trpa1': '#F06292',
       'trpc1': '#4FC3F7', 'trpc3': '#FFB74D', 'trpc6': '#BA68C8'}


def readTable(path):
    names = None
    rows = []
    with open(path, 'r') as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith('#'):
                if names is None:
                    names = line.lstrip('#').strip().split('\t')
                    names = [n.strip() for n in names]
                continue
            parts = line.split()
            rows.append(parts)
    if names is None:
        raise SystemExit('No header line found in ' + path)
    ncols = len(names)
    good = [r for r in rows if len(r) == ncols]
    data = np.array(good, dtype=float)
    return {n: data[:, i] for i, n in enumerate(names)}


def pick(table, *prefixes):
    """Return the column whose name starts with one of the prefixes, or None."""
    for p in prefixes:
        for name in table:
            if name == p or name.startswith(p + '('):
                return table[name]
    return None


def style(ax, title, ylabel, xlabel=None):
    ax.set_facecolor(PANEL)
    ax.set_title(title, color=TEXT, fontsize=10, loc='left')
    ax.set_ylabel(ylabel, color=TEXT, fontsize=9)
    if xlabel:
        ax.set_xlabel(xlabel, color=TEXT, fontsize=9)
    ax.tick_params(colors=TEXT, labelsize=8)
    ax.grid(True, color=GRID, lw=0.5, alpha=0.7)
    for s in ax.spines.values():
        s.set_edgecolor(SPINE)


def addLegend(ax):
    handles, labels = ax.get_legend_handles_labels()
    if handles:
        leg = ax.legend(fontsize=7, loc='upper right', facecolor=BG, edgecolor=SPINE)
        for t in leg.get_texts():
            t.set_color(TEXT)


def main():
    path = sys.argv[1]
    outPng = sys.argv[2] if len(sys.argv) > 2 else None
    tab = readTable(path)
    t = tab[[n for n in tab if n.startswith('t(')][0]]

    fig, axs = plt.subplots(2, 3, figsize=(15, 7), sharex=True)
    fig.patch.set_facecolor(BG)
    fig.suptitle(os.path.basename(path), color=TEXT, fontsize=11)
    ax = axs.ravel()

    # 1. pressure and tension
    p = pick(tab, 'P')
    td = pick(tab, 'Tension_dend', 'Tension')
    ts = pick(tab, 'Tension_soma')
    style(ax[0], 'Pressure and tension', 'P (MPa)')
    if p is not None:
        ax[0].plot(t, p / 1e6, color=COL['P'], lw=1.2, label='P (MPa)')
    ax0b = ax[0].twinx()
    if td is not None:
        ax0b.plot(t, td, color=COL['T'], lw=1.0, label='Tension dend (mN/m)')
    if ts is not None:
        ax0b.plot(t, ts, color=COL['T'], lw=1.0, ls='--', label='Tension soma (mN/m)')
    ax0b.set_ylabel('Tension (mN/m)', color=TEXT, fontsize=9)
    ax0b.tick_params(colors=TEXT, labelsize=8)
    for sp in ax0b.spines.values():
        sp.set_edgecolor(SPINE)
    h1, l1 = ax[0].get_legend_handles_labels()
    h2, l2 = ax0b.get_legend_handles_labels()
    if h1 or h2:
        leg = ax[0].legend(h1 + h2, l1 + l2, fontsize=7, loc='upper right', facecolor=BG, edgecolor=SPINE)
        for tx in leg.get_texts():
            tx.set_color(TEXT)

    # 2. voltage
    style(ax[1], 'Membrane potential', 'V (mV)')
    for key, lab, c in (('V_dend', 'dendrite', COL['dend']), ('V_soma', 'soma', COL['soma'])):
        y = pick(tab, key)
        if y is not None:
            ax[1].plot(t, y, color=c, lw=1.2, label=lab)
    addLegend(ax[1])

    # 3. calcium (mM -> uM)
    style(ax[2], '[Ca]i', '[Ca]i (uM)')
    for key, lab, c in (('Ca_dend', 'dendrite', COL['dend']), ('Ca_soma', 'soma', COL['soma'])):
        y = pick(tab, key)
        if y is not None:
            ax[2].plot(t, y * 1000.0, color=c, lw=1.2, label=lab)
    addLegend(ax[2])

    # 4. mechanosensitive currents: solid = dendrite, dashed = soma
    style(ax[3], 'Mechanosensitive I  (solid = dendrite, dashed = soma)', 'I (mA/cm2)', 't (ms)')
    for chan, lab in (('piezo1', 'Piezo1'), ('piezo2', 'Piezo2'),
                      ('trpv4', 'TRPV4'), ('trpa1', 'TRPA1')):
        yd = pick(tab, 'i' + chan + '_d')
        ysm = pick(tab, 'i' + chan + '_s')
        if yd is not None:
            ax[3].plot(t, yd, color=COL[chan], lw=1.2, label=lab)
        if ysm is not None:
            ax[3].plot(t, ysm, color=COL[chan], lw=1.0, ls='--')
    addLegend(ax[3])

    # 5. TRPC currents (only in files that record them), otherwise the total mechanosensitive current
    hasTrpc = any(pick(tab, k) is not None for k in ('itrpc1_s', 'itrpc3_s', 'itrpc6_s'))
    if hasTrpc:
        style(ax[4], 'TRPC currents, soma', 'I (mA/cm2)', 't (ms)')
        for key, lab in (('itrpc1_s', 'TRPC1'), ('itrpc3_s', 'TRPC3'), ('itrpc6_s', 'TRPC6')):
            y = pick(tab, key)
            if y is not None:
                ax[4].plot(t, y, color=COL[lab.lower()], lw=1.1, label=lab)
    else:
        style(ax[4], 'Total mechanosensitive current (no TRPC recorded)', '|I| (mA/cm2)', 't (ms)')
        y = pick(tab, 'i_mech')
        if y is not None:
            ax[4].plot(t, y, color=COL['P'], lw=1.1, label='i_mech')
    addLegend(ax[4])

    # 6. Ca source term
    style(ax[5], 'Ca influx added per step', 'delta_ca (mM)', 't (ms)')
    y = pick(tab, 'delta_ca')
    if y is not None:
        ax[5].plot(t, y, color=COL['dend'], lw=1.1, label='delta_ca')
    addLegend(ax[5])

    fig.tight_layout(rect=(0, 0, 1, 0.96))

    if outPng:
        fig.savefig(outPng, dpi=110, facecolor=BG)
        print('saved', outPng)
    else:
        plt.show()


if __name__ == '__main__':
    main()
