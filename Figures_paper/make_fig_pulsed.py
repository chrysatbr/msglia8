"""Publication-style figure from Text results/FUS_pulsed.txt (reads header names; read-only on the data)."""
import sys, os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

SRC = sys.argv[1] if len(sys.argv) > 1 else r'C:\Users\xrysa\msglia8\Text results\FUS_pulsed.txt'
OUT = sys.argv[2] if len(sys.argv) > 2 else r'C:\Users\xrysa\msglia8\Figures_paper\Fig_pulsed_FUS'

names, rows = None, []
with open(SRC) as f:
    for line in f:
        line = line.strip()
        if not line:
            continue
        if line.startswith('#'):
            if names is None:
                names = [n.strip() for n in line.lstrip('#').strip().split('\t')]
            continue
        p = line.split()
        rows.append(p)
rows = [r for r in rows if len(r) == len(names)]
d = np.array(rows, dtype=float)
T = {n: d[:, i] for i, n in enumerate(names)}


def col(prefix):
    for n in T:
        if n == prefix or n.startswith(prefix + '('):
            return T[n]
    raise KeyError(prefix)


t = col('t')
P = col('P') / 1e6
Ten = col('Tension_dend')
Vd, Vs = col('V_dend'), col('V_soma')
Cad, Cas = col('Ca_dend') * 1e6, col('Ca_soma') * 1e6   # mM -> nM
cur = [('Piezo1', 'ipiezo1_d', '#1f77b4'), ('Piezo2', 'ipiezo2_d', '#ff7f0e'),
       ('TRPV4', 'itrpv4_d', '#2ca02c'), ('TRPA1', 'itrpa1_d', '#d62728')]

plt.rcParams.update({'font.size': 9, 'axes.linewidth': 0.8, 'font.family': 'DejaVu Sans',
                     'axes.spines.top': False, 'axes.spines.right': False})
fig, ax = plt.subplots(4, 1, figsize=(5.2, 7.6), sharex=True,
                       gridspec_kw={'height_ratios': [0.8, 1.2, 1.2, 1.4]})

ax[0].plot(t, P, color='k', lw=1.2)
ax[0].set_ylabel('P (MPa)')
a2 = ax[0].twinx()
a2.spines['right'].set_visible(True)
a2.plot(t, Ten, color='#888888', lw=1.0, ls='--')
a2.set_ylabel('Tension (mN/m)', color='#555555')

ax[1].plot(t, Vd, color='#1f77b4', lw=1.2, label='Dendrite')
ax[1].plot(t, Vs, color='#2ca02c', lw=1.2, ls='--', label='Soma')
ax[1].set_ylabel('$V_m$ (mV)')
ax[1].legend(frameon=False, loc='lower right', fontsize=8)

ax[2].plot(t, Cad, color='#1f77b4', lw=1.2, label='Dendrite')
ax[2].plot(t, Cas, color='#2ca02c', lw=1.2, ls='--', label='Soma')
ax[2].set_ylabel('[Ca$^{2+}$]$_i$ (nM)')
ax[2].legend(frameon=False, loc='upper right', fontsize=8)

for lab, key, c in cur:
    ax[3].plot(t, col(key), color=c, lw=1.2, label=lab)
ax[3].set_ylabel('Current density (mA/cm$^2$)')
ax[3].set_xlabel('Time (ms)')
ax[3].legend(frameon=False, loc='lower right', fontsize=8, ncol=2)

for a, s in zip(ax, 'ABCD'):
    a.text(-0.16, 1.02, s, transform=a.transAxes, fontsize=11, fontweight='bold')
ax[3].set_xlim(0, t.max())
fig.tight_layout()
for ext in ('png', 'pdf'):
    fig.savefig(OUT + '.' + ext, dpi=300, facecolor='white')
print('saved', OUT)
print('V range  dend: %.1f .. %.1f mV;  Ca dend max %.0f nM, soma max %.0f nM' % (Vd.min(), Vd.max(), Cad.max(), Cas.max()))
