import numpy as np
import matplotlib.pyplot as plt
import os

# =============================================================================
# PATHS
# =============================================================================
BASE = "C:/Users/xrysa/msglia8/Results cytokines_new_embc"

FILES = {
    'activated': [
        f"{BASE}/m23_tsirka/results 2500 ms.txt",
        f"{BASE}/m30_tsirka/results real 192.75s.txt",
        f"{BASE}/m32_tsirka/results 228.16.txt",
    ],
    'rested': [
        f"{BASE}/ohgomori_15/results 3193s.txt",
        f"{BASE}/ohgomori_100.1/results_real 3984.5s.txt",
        f"{BASE}/ohgomori_100.6/results 5669.1s.txt",
    ]
}

OUTPUT_DIR = f"{BASE}/figures"

COLS = {
    'IL1b': {'dend': 5, 'soma': 8},
    'IL6':  {'dend': 6, 'soma': 9},
    'TNFa': {'dend': 7, 'soma': 10},
}

# Activated = red shades, Rested = blue shades
# soma solid, dendrite dashed
STYLE = {
    'activated': {'soma': {'color':'#E64B35', 'ls':'-',  'lw':1.0, 'alpha':0.9},
                  'dend': {'color':'#E64B35', 'ls':'--', 'lw':0.8, 'alpha':0.7}},
    'rested':    {'soma': {'color':'#4DBBD5', 'ls':'-',  'lw':1.0, 'alpha':0.9},
                  'dend': {'color':'#4DBBD5', 'ls':'--', 'lw':0.8, 'alpha':0.7}},
}

CYTS        = ['IL1b', 'IL6', 'TNFa']
LABELS      = ['IL-1\u03b2', 'IL-6', 'TNF-\u03b1']
BASELINE_MS = 500

# =============================================================================
# HELPERS
# =============================================================================
def load_file(path):
    rows = []
    with open(path, 'r') as f:
        for line in f:
            s = line.strip()
            if not s or s[0].isalpha():
                continue
            try:
                rows.append([float(x) for x in s.split('\t')])
            except:
                pass
    return np.array(rows)

def with_baseline(t_ms, vals):
    n  = 100
    dt = t_ms[1] - t_ms[0]
    tb = np.linspace(0, BASELINE_MS - dt, n)
    t_all = np.concatenate([tb, t_ms + BASELINE_MS])
    v_all = np.concatenate([np.zeros(n), vals])
    t_pct = (t_all - t_all[0]) / (t_all[-1] - t_all[0]) * 100
    return t_pct, v_all

# =============================================================================
# FIGURE  -  1 row x 3 columns, 12 curves per panel
# =============================================================================
def make_fig():
    plt.rcParams.update({
        'font.family': 'sans-serif',
        'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'],
        'font.size': 9, 'axes.titlesize': 9,
        'axes.labelsize': 9, 'xtick.labelsize': 8,
        'ytick.labelsize': 8, 'legend.fontsize': 8,
        'axes.linewidth': 0.5, 'figure.dpi': 300,
        'savefig.dpi': 300,
        'axes.spines.top': False, 'axes.spines.right': False,
    })

    fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.8))
    fig.subplots_adjust(wspace=0.42, left=0.09, right=0.97,
                        top=0.88, bottom=0.18)

    t_ms_last = None

    for ci, (cyt, lbl) in enumerate(zip(CYTS, LABELS)):
        ax = axes[ci]

        for group in ['activated', 'rested']:
            for path in FILES[group]:
                if not os.path.exists(path):
                    print(f"File not found: {path}")
                    continue
                arr  = load_file(path)
                t_ms = arr[:, 0]
                t_ms_last = t_ms

                # soma - solid
                t_pct, soma = with_baseline(t_ms, arr[:, COLS[cyt]['soma']])
                ax.plot(t_pct, soma, **STYLE[group]['soma'])

                # dendrite - dashed
                t_pct, dend = with_baseline(t_ms, arr[:, COLS[cyt]['dend']])
                ax.plot(t_pct, dend, **STYLE[group]['dend'])

        # stimulus onset line
        if t_ms_last is not None:
            onset = BASELINE_MS / (BASELINE_MS + (t_ms_last[-1] - t_ms_last[0])) * 100
            ax.axvline(x=onset, color='gray', ls='--', lw=0.5, alpha=0.6)

        ax.set_title(f'Soma (\u2014) vs Dendrite (--)',
                     fontsize=9)
        ax.set_xlabel('Normalized Time (%)', fontsize=10)
        ax.set_ylabel(f'Concentration', fontsize=10)
        ax.ticklabel_format(style='sci', axis='y', scilimits=(0, 0))
        ax.yaxis.get_offset_text().set_fontsize(8)

    # shared legend
    # from matplotlib.lines import Line2D
    # handles = [
    #     Line2D([0],[0], color='#E64B35', lw=1.5, ls='-',  label='Activated Soma'),
    #     Line2D([0],[0], color='#E64B35', lw=1.0, ls='--', label='Activated Dendrite'),
    #     Line2D([0],[0], color='#4DBBD5', lw=1.5, ls='-',  label='Rested Soma'),
    #     Line2D([0],[0], color='#4DBBD5', lw=1.0, ls='--', label='Rested Dendrite'),
    # ]
    # fig.legend(handles=handles, loc='upper center', ncol=4,
    #            fontsize=7.5, frameon=False, bbox_to_anchor=(0.5, 1.02))

    os.makedirs(OUTPUT_DIR, exist_ok=True)
    out = os.path.join(OUTPUT_DIR, 'soma_dend.png')
    plt.savefig(out, dpi=300, bbox_inches='tight')
    plt.close()
    print("Saved:", out)

if __name__ == '__main__':
    make_fig()