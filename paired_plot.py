"""Patient-level comparison of the two TMT exports."""
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt

from figures import BLUE, RUST, save_figure, read_table


def paired_figure(data_dir: Path, figure_dir: Path):
    source = 'Table_S17_same_TMT_patient_contrasts.tsv'
    cases = [row for row in read_table(data_dir / source) if row['contrast'] == 'CD']
    end = max(abs(float(row[field])) for row in cases for field in ('CDAP', 'MaxQuant'))
    limit = np.ceil((end + .10) * 2) / 2
    fig, axes = plt.subplots(1, 2, figsize=(10.1, 5.15), sharex=True, sharey=True)
    for ax, key, title in zip(axes, ('DIA44','outside_DIA44'),
                              ('A   Patients with complete DIA data','B   Other patients with TMT data'), strict=True):
        group = [row for row in cases if row['group'] == key]
        x, y = (np.array([float(row[field]) for row in group]) for field in ('CDAP','MaxQuant'))
        switched = x * y < 0
        ax.set_xlim(-limit,limit)
        ax.set_ylim(-limit,limit)
        ax.set_aspect('equal', adjustable='box')
        ax.plot([-limit,limit],[-limit,limit],color='#c8d0d4',lw=1,ls='--',zorder=0)
        ax.axhline(0, color='#56666c', lw=.9, zorder=0)
        ax.axvline(0, color='#56666c', lw=.9, zorder=0)
        for different,marker,color,label in [(False,'o',BLUE,'Same sign'),(True,'^',RUST,'Opposite signs')]:
            mask = switched == different
            ax.scatter(x[mask], y[mask], s=35 if different else 28, marker=marker,
                       c=color, alpha=.88, edgecolors='white', linewidths=.42, label=label)
        ax.set_title(title, loc='left', fontsize=11.2, pad=20)
        ax.text(0, 1.018, f'{switched.sum()} of {len(group)} with opposite signs', transform=ax.transAxes, fontsize=10)
        ax.set_xlabel('CDAP contrast (log₂ units)')
        ax.spines[['left','bottom']].set_color('#a3aeb2')
    axes[0].set_ylabel('Hu MaxQuant contrast (log₂ units)')
    fig.legend(*axes[0].get_legend_handles_labels(), loc='lower center', ncol=2,frameon=False, bbox_to_anchor=(.51, -.008))
    fig.subplots_adjust(left=.08, right=.982, top=.88, bottom=.18, wspace=.13)
    return save_figure(fig,figure_dir,1,'paired_TMT',[source],
                       'Tumour minus adjacent change of SDHC minus that of SDHD, on the reported log2 scales.')
