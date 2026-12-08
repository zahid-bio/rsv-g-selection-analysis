"""Plot every declared sequence-to-FEL calibration with binomial uncertainty."""
import csv
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]


def main():
    with (ROOT/'results/revision/power_simulation/summary.csv').open() as handle:
        rows = list(csv.DictReader(handle))
    assert len(rows) == 16 and all(int(r['completed']) == 20 for r in rows), 'All 160 declared fits must finish first'
    scenarios = ['null', 'CCR3', 'CCR12', 'CX3C3']
    labels = ['No positives', '3 CCR positives', '12 CCR positives', '3 CX3C positives']
    colors = ['#707070', '#4486ad', '#609949', '#ae7150']
    fig, axes = plt.subplots(2, 2, figsize=(11, 6.8), sharey=True)
    for i, (dataset, title) in enumerate([('rsv_a', 'RSV-A'), ('rsv_b', 'RSV-B')]):
        for j, target in enumerate(['CCR', 'CX3C']):
            ax = axes[i, j]
            sub = [next(r for r in rows if r['dataset'] == dataset and r['scenario'] == s and r['target_region'] == target) for s in scenarios]
            y = np.array([float(r['rejection_probability']) for r in sub])
            lower = y - np.array([float(r['ci95_low']) for r in sub])
            upper = np.array([float(r['ci95_high']) for r in sub]) - y
            ax.bar(range(4), y, color=colors, alpha=.85)
            ax.errorbar(range(4), y, yerr=[lower, upper], fmt='none', ecolor='black', capsize=4)
            for k, r in enumerate(sub):
                ax.text(k, float(r['ci95_high'])+.025, f"{r['rejections']}/20", ha='center', fontsize=9)
            ax.set_xticks(range(4), labels, fontsize=8, rotation=10)
            ax.set_ylim(0, 1.12)
            ax.set_yticks(np.linspace(0, 1, 6))
            ax.set_ylabel('Enrichment rejection probability')
            ax.set_title(f'{title}: {target} test')
            ax.grid(axis='y', alpha=.2)
    fig.suptitle('Sequence-to-FEL calibration on fixed observed phylogenies', fontsize=13, fontweight='bold')
    fig.text(.5, .015, '20 replicates per subtype/scenario; exact 95% binomial intervals. Background ω=0.5, positive sites ω=5.\n'
             'Exact hypergeometric enrichment at 0.05 per target; sampling, alignment, and topology uncertainty are excluded.',
             ha='center', fontsize=9)
    fig.tight_layout(rect=[0, .08, 1, .96])
    path = ROOT/'figures/revision_sequence_power.png'
    fig.savefig(path, dpi=300)
    plt.close(fig)
    print(path)


if __name__ == '__main__':
    main()
