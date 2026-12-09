#!/usr/bin/env python3
import numpy as np
import matplotlib.pyplot as plt
import os

# =============================================================================
# OUTPUT DIRECTORY
# =============================================================================
OUTPUT_DIR = 'C:/Users/xrysa/msglia1-main/Results cytocines/figures'

# =============================================================================
# STYLE
# =============================================================================
def setup_style():
    plt.rcParams.update({
        'font.family': 'sans-serif',
        'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'],
        'font.size': 9,
        'axes.titlesize': 10,
        'axes.labelsize': 9,
        'xtick.labelsize': 8,
        'ytick.labelsize': 8,
        'legend.fontsize': 8,
        'axes.linewidth': 0.5,
        'lines.linewidth': 1.2,
        'figure.dpi': 300,
        'savefig.dpi': 300,
        'axes.spines.top': False,
        'axes.spines.right': False,
    })

COLORS = {
    'pathological': '#E64B35',
    'physiological': '#4DBBD5',
    'path_light': '#E64B3550',
    'phys_light': '#4DBBD550',
}

# =============================================================================
# DATA PATHS
# =============================================================================
CYTOKINE_CONFIG = {
    'pathological': [
        {
            'IL1b': 'C:/Users/xrysa/msglia1-main/Results cytocines/m23_tsirka/2500ms/IL1b_dynamics real time 300.09 s.txt',
            'IL6':  'C:/Users/xrysa/msglia1-main/Results cytocines/m23_tsirka/2500ms/IL6_dynamics real 62.18s.txt',
            'TNFa': 'C:/Users/xrysa/msglia1-main/Results cytocines/m23_tsirka/2500ms/TNFa_dynamics real time 73.14.txt',
        },
        {
            'IL1b': 'C:/Users/xrysa/msglia1-main/Results cytocines/m30_tsirka/2500ms/IL1b_dynamics_real 136.54s.txt',
            'IL6':  'C:/Users/xrysa/msglia1-main/Results cytocines/m30_tsirka/2500ms/IL6_dynamics real 26.36s.txt',
            'TNFa': 'C:/Users/xrysa/msglia1-main/Results cytocines/m30_tsirka/2500ms/TNFa_dynamics real 34.62s.txt',
        },
        {
            'IL1b': 'C:/Users/xrysa/msglia1-main/Results cytocines/m32_tsirka/2500ms/IL1b_dynamics 203.84s.txt',
            'IL6':  'C:/Users/xrysa/msglia1-main/Results cytocines/m32_tsirka/2500ms/IL6_dynamics 32.51s.txt',
            'TNFa': 'C:/Users/xrysa/msglia1-main/Results cytocines/m32_tsirka/2500ms/TNFa_dynamics real 45.92s.txt',
        },
    ],
    'physiological': [
        {
            'IL1b': 'C:/Users/xrysa/msglia1-main/Results cytocines/ohgomori 15/2500ms/IL1b_dynamics 2685.8s.txt',
            'IL6':  'C:/Users/xrysa/msglia1-main/Results cytocines/ohgomori 15/2500ms/IL6_dynamics 448.47s.txt',
            'TNFa': 'C:/Users/xrysa/msglia1-main/Results cytocines/ohgomori 15/2500ms/TNFa_dynamics 290.98s.txt',
        },
        {
            'IL1b': 'C:/Users/xrysa/msglia1-main/Results cytocines/ohgomori 100.1/2500ms/IL1b_dynamics real 3008.4s.txt',
            'IL6':  'C:/Users/xrysa/msglia1-main/Results cytocines/ohgomori 100.1/2500ms/IL6_dynamics 565.93s.txt',
            'TNFa': 'C:/Users/xrysa/msglia1-main/Results cytocines/ohgomori 100.1/2500ms/TNFa_dynamics real 685.33s.txt',
        },
        {
            'IL1b': 'C:/Users/xrysa/msglia1-main/Results cytocines/ohgomori 100.6/2500ms/IL1b_dynamics 2780.5s.txt',
            'IL6':  'C:/Users/xrysa/msglia1-main/Results cytocines/ohgomori 100.6/2500ms/IL6_dynamics 933.6s.txt',
            'TNFa': 'C:/Users/xrysa/msglia1-main/Results cytocines/ohgomori 100.6/2500ms/TNFa_dynamics 520.38s.txt',
        },
    ],
}

COL_MAP = {'IL1b': 3, 'IL6': 2, 'TNFa': 2}

# =============================================================================
# DATA LOADING
# =============================================================================
def load_cytokine_data(config):
    all_data = {}
    for group in ['pathological', 'physiological']:
        all_data[group] = []
        for cell_files in config[group]:
            cell_data = {}
            for file_type, filepath in cell_files.items():
                if os.path.exists(filepath):
                    try:
                        data = np.loadtxt(filepath)
                        cell_data[file_type] = data
                    except:
                        pass
            if cell_data:
                all_data[group].append(cell_data)
    return all_data

# =============================================================================
# TIME COURSE WITH 500ms BASELINE
# =============================================================================
def get_time_course(cytokine_data, group, file_type, col_idx):
    time_arrays  = []
    value_arrays = []

    for cell_data in cytokine_data[group]:
        if file_type in cell_data:
            data = cell_data[file_type]
            if col_idx < data.shape[1]:
                time_arrays.append(data[:, 0])
                value_arrays.append(data[:, col_idx])

    if not time_arrays:
        return None, None, None

    min_time    = max(t[0]  for t in time_arrays)
    max_time    = min(t[-1] for t in time_arrays)
    common_time = np.linspace(min_time, max_time, 1000)

    interpolated = []
    for time, values in zip(time_arrays, value_arrays):
        interp_values = np.interp(common_time, time, values)
        interpolated.append(interp_values)

    interpolated = np.array(interpolated)
    mean = np.mean(interpolated, axis=0)
    sem  = np.std(interpolated,  axis=0) / np.sqrt(len(interpolated))

    # 500 ms flat baseline
    n_base  = 100
    dt      = common_time[1] - common_time[0]
    t_base  = np.linspace(0, 500 - dt, n_base)
    t_shift = common_time + 500
    z       = np.zeros(n_base)

    common_time = np.concatenate([t_base,  t_shift])
    mean        = np.concatenate([z,       mean])
    sem         = np.concatenate([z,       sem])

    return common_time / 1000, mean, sem   # ms -> s

# =============================================================================
# FIGURE  -  1 row x 3 columns
# =============================================================================
def create_figure(cytokine_data, output_dir):
    setup_style()

    fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.8))
    fig.subplots_adjust(wspace=0.40, left=0.08, right=0.97,
                        top=0.88, bottom=0.18)

    cytokines = [
        ('IL1b', COL_MAP['IL1b'], 'IL-1\u03b2'),
        ('IL6',  COL_MAP['IL6'],  'IL-6'),
        ('TNFa', COL_MAP['TNFa'], 'TNF-\u03b1'),
    ]

    for idx, (file_type, col, title) in enumerate(cytokines):
        ax = axes[idx]

        for group, color, lcolor in [
            ('pathological', COLORS['pathological'], COLORS['path_light']),
            ('physiological', COLORS['physiological'], COLORS['phys_light']),
        ]:
            time, mean, sem = get_time_course(cytokine_data, group,
                                              file_type, col)
            if time is not None:
                ax.plot(time, mean, color=color, linewidth=1.2)
                ax.fill_between(time, mean - sem, mean + sem,
                                color=lcolor, linewidth=0)

        ax.axvline(x=0.5, color='gray', linestyle='--',
                   linewidth=0.6, alpha=0.7)

        ax.set_title(title, fontsize=10, fontweight='bold')
        ax.set_xlabel('Time (s)', fontsize=10)
        ax.set_ylabel('Concentration', fontsize=10)
        ax.ticklabel_format(style='scientific', axis='y', scilimits=(0, 0))
        ax.yaxis.get_offset_text().set_fontsize(8)

        if idx == 0:
            ax.plot([], [], color=COLORS['pathological'], lw=1.5)
            ax.plot([], [], color=COLORS['physiological'], lw=1.5)
            ax.legend(frameon=False, loc='upper right', fontsize=8)

    os.makedirs(output_dir, exist_ok=True)
    out = os.path.join(output_dir, 'cytokines_embc.png')
    plt.savefig(out, dpi=300, bbox_inches='tight')
    plt.close()
    print("Saved:", out)

# =============================================================================
# RUN
# =============================================================================
if __name__ == '__main__':
    cytokine_data = load_cytokine_data(CYTOKINE_CONFIG)
    create_figure(cytokine_data, OUTPUT_DIR)