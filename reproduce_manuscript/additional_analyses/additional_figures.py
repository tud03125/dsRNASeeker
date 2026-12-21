#!/usr/bin/env python3
"""Figures added in December 2026: revised Figure 2 and the candidate funnel (Figure S7).

Drawn from processed files in the repository. No scores are recomputed except the
equal-weight mean of the seven evidence channels.

Usage:  python additional_figures.py --repo <repo root> --out <output folder>
"""
import argparse
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib
import matplotlib.pyplot as plt
from sklearn.metrics import precision_recall_curve, roc_curve, average_precision_score, roc_auc_score

F = ['orientation_adps', 'annotation_adps', 'case_expression_adps', 'energy_adps',
     'interface_adps', 'case_editing_adps', 'RI_adps']
STUDIES = [('FLAG_308489', 'FLAG-ZBP1, 1 kb', (75, 52)), ('J2_244103', 'J2, 1 kb', (642, 575)),
           ('Z22_184962', 'Z22, 5 kb (diagnostic)', (20, 38))]
# method, label, colour, line style, width
METHODS = [('ADPS', 'ADPS', '#1f77b4', '-', 2.0),
           ('Supervised', 'Supervised ML', '#d9730d', '-', 1.2),
           ('Equal', 'Equal-weight mean', '#333333', (0, (5, 2)), 1.2),
           ('EER', 'EER projected', '#238b69', (0, (1, 1.5)), 1.3),
           ('dsRNAscan', 'dsRNAscan two-arm match', '#7a52a3', (0, (4, 1.5, 1, 1.5)), 1.2),
           ('case_expression_adps', 'TE expression alone', '#b33e38', (0, (8, 2, 2, 2)), 1.2)]


def draw_figure2(repo):
    m = repo / 'reproduce_manuscript/benchmark_sensitivity/01_benchmarks'
    fig, ax = plt.subplots(3, 2, figsize=(7.2, 8.3))
    summary = []
    for i, (st, title, expected) in enumerate(STUDIES):
        d = pd.read_csv(m / f'{st}_verified_labeled_scores.csv'); y = d.label.astype(int).to_numpy()
        assert (int(y.sum()), len(y) - int(y.sum())) == expected
        d['Equal'] = d[F].mean(axis=1)
        for meth, label, col, ls, lw in METHODS:
            s = d[meth].to_numpy(float)
            pr, re, _ = precision_recall_curve(y, s); fpr, tpr, _ = roc_curve(y, s)
            z = 4 if meth == 'ADPS' else 3
            ax[i, 0].step(re, pr, where='post', color=col, ls=ls, lw=lw, label=label, zorder=z)
            ax[i, 1].plot(fpr, tpr, color=col, ls=ls, lw=lw, label=label, zorder=z)
            summary.append((st, label, average_precision_score(y, s), roc_auc_score(y, s)))
        ax[i, 0].axhline(y.mean(), color='0.55', ls=':', lw=1.0, label='Prevalence or chance', zorder=1)
        ax[i, 1].plot([0, 1], [0, 1], color='0.55', ls=':', lw=1.0, zorder=1)
        for j, (xl, yl, kind) in enumerate([('Recall', 'Precision', 'precision-recall'), ('False-positive rate', 'True-positive rate', 'ROC')]):
            z = ax[i, j]
            z.set(xlim=(-0.02, 1.02), ylim=(-0.02, 1.04), xticks=np.arange(0, 1.01, .2), yticks=np.arange(0, 1.01, .2), ylabel=yl)
            z.set_title(f'{title}: {kind}', loc='left')
            if i == 2:
                z.set_xlabel(xl)
            else:
                z.set_xticklabels([])
    h, l = ax[0, 0].get_legend_handles_labels()
    fig.legend(h, l, loc='lower center', ncol=4, frameon=False, handlelength=3.2, columnspacing=1.6, bbox_to_anchor=(0.5, 0.0))
    fig.subplots_adjust(left=0.085, right=0.985, top=0.965, bottom=0.115, hspace=0.24, wspace=0.24)
    return fig, pd.DataFrame(summary, columns=['study', 'method', 'AP', 'ROC_AUC'])


def funnel_counts(repo):
    R = repo / 'reproduce_manuscript'
    cap = pd.read_csv(R / 'data/candidate_generation_capture/GSE308488_FLAG_candidate_generation_capture_by_window.tsv', sep='\t')
    oc = pd.read_csv(R / 'benchmark_sensitivity/01_benchmarks/ORIENTATION_COUNTS.csv')
    ids = set(l.strip() for l in open(R / 'data/candidate_generation_capture/GSE308488_FLAG_HSV1_positive_cluster_ids.txt'))
    bed = pd.read_csv(R / 'data/candidate_generation_capture/GSE308488_dsRNA_cluster_intervals.sorted.bed', sep='\t', header=None,
                      names=['chrom', 'start', 'end', 'cid', 'score', 'strand', 'block'])
    pos = bed[bed.cid.isin(ids)]
    arms = pd.read_csv(R / 'data/candidate_generation_capture/GSE308489_w1000.candidate_arms.bed', sep='\t', header=None,
                       names=['chrom', 'start', 'end', 'pair_id', 'arm'])
    hit = set()
    for ch, pc in pos.groupby('chrom'):
        a = arms[arms.chrom == ch]; ps, pe = pc.start.to_numpy(), pc.end.to_numpy()
        for s, e, pid in zip(a.start.to_numpy(), a.end.to_numpy(), a.pair_id.to_numpy()):
            if ((ps < e) & (pe > s)).any():
                hit.add(pid)
    full = pd.read_csv(R / 'benchmark_sensitivity/01_benchmarks/inputs/FLAG_308489.csv.gz')
    inc = full[full.pair_id.isin(hit)]
    link = dict(pairs_in_published_clusters=len(inc), of_which_positive=int(inc.label.eq(1).sum()), of_which_negative=int(inc.label.eq(0).sum()),
                of_which_unlabeled=int(inc.label.isna().sum()), labeled_positive_total=int(full.label.eq(1).sum()))
    rows = []
    for st, name in [('FLAG_308489', 'FLAG-ZBP1 (1 kb)'), ('J2_244103', 'J2 (1 kb)'), ('Z22_184962', 'Z22 (5 kb)')]:
        o = oc[oc.study.eq(st)].set_index('orientation'); inv = o.loc['inverted']
        rows.append(dict(benchmark=name, all_candidates=int(o.candidates.sum()), genomically_inverted=int(inv.candidates),
                         labeled_inverted=int(inv.positives + inv.negatives), positive_inverted=int(inv.positives),
                         genomically_direct=int(o.loc['direct'].candidates), positive_direct=int(o.loc['direct'].positives),
                         negative_direct=int(o.loc['direct'].negatives)))
    return cap, pd.DataFrame(rows), link


def draw_funnel(repo):
    cap, cand, link = funnel_counts(repo)
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 2.9), gridspec_kw=dict(width_ratios=[0.8, 1.25]))
    n = int(cap.n_positive_clusters.iloc[0]); byw = cap.set_index('window_bp').n_captured_by_candidate_arm
    labels = ['Published FLAG-ZBP1-\npositive clusters', 'Overlap a candidate\narm at 5 kb', 'Overlap a candidate\narm at 2 kb', 'Overlap a candidate\narm at 1 kb']
    vals = [n, int(byw[5000]), int(byw[2000]), int(byw[1000])]
    ypos = np.arange(len(vals))[::-1]
    a.barh(ypos, vals, color=['0.6', '#1f77b4', '#1f77b4', '#1f77b4'], height=0.62)
    for yv, v in zip(ypos, vals):
        a.text(v + 4, yv, f'{v}' if v == n else f'{v} ({100 * v / n:.1f}%)', va='center', ha='left', fontsize=8)
    a.set_yticks(ypos); a.set_yticklabels(labels); a.set_xlim(0, n * 1.45); a.set_xticks([0, 50, 100, 150]); a.set_xlabel('Clusters'); a.set_ylim(-0.6, len(vals) - 0.4)
    a.set_title('Published clusters reached', loc='left')
    stages = ['all_candidates', 'genomically_inverted', 'labeled_inverted', 'positive_inverted']
    xl = ['All\ncandidates', 'Genomically\ninverted', 'Inverted,\nlabeled', 'Inverted,\npositive']
    style = {'FLAG-ZBP1 (1 kb)': ('#1f77b4', 'o', '-'), 'J2 (1 kb)': ('#d9730d', 's', (0, (5, 2))), 'Z22 (5 kb)': ('#7a52a3', '^', (0, (1, 1.5)))}
    for r in cand.itertuples(index=False):
        col, mk, ls = style[r.benchmark]; v = [getattr(r, s) for s in stages]
        b.plot(range(4), v, color=col, marker=mk, ls=ls, lw=1.3, ms=5)
        b.annotate(f'{r.benchmark.split(" (")[0]}: {v[-1]:,}', (3, v[-1]), xytext=(8, 0), textcoords='offset points', va='center', color=col, fontsize=8)
    b.set_yscale('log'); b.set_ylim(1.5, 40000); b.set_yticks([10, 100, 1000, 10000]); b.set_yticklabels(['10', '100', '1k', '10k'])
    b.set_xticks(range(4)); b.set_xticklabels(xl); b.set_xlim(-0.35, 4.75); b.set_ylabel('Candidate pairs')
    b.set_title('Candidates kept at each step', loc='left')
    fig.subplots_adjust(left=0.2, right=0.985, top=0.88, bottom=0.2, wspace=0.3)
    fig.text(0.008, 0.93, 'A', fontweight='bold', fontsize=10); fig.text(0.50, 0.93, 'B', fontweight='bold', fontsize=10)
    return fig, cap, cand, link


if __name__ == '__main__':
    p = argparse.ArgumentParser(); p.add_argument('--repo', type=Path, required=True); p.add_argument('--out', type=Path, required=True)
    q = p.parse_args(); q.out.mkdir(parents=True, exist_ok=True)
    matplotlib.use('Agg')
    plt.rcParams.update({'font.size': 9, 'axes.titlesize': 9, 'axes.labelsize': 9, 'xtick.labelsize': 7, 'ytick.labelsize': 7, 'legend.fontsize': 8,
                         'axes.spines.top': False, 'axes.spines.right': False, 'savefig.dpi': 400, 'pdf.fonttype': 42})
    fig, metrics = draw_figure2(q.repo)
    metrics.to_csv(q.out / 'Figure2_metrics.csv', index=False)
    fig.savefig(q.out / 'Figure2_revised.png'); plt.close(fig)
    fig, cap, cand, link = draw_funnel(q.repo); fig.savefig(q.out / 'FigureS7_candidate_funnel.png'); plt.close(fig)
    cand.to_csv(q.out / 'FigureS7_candidate_counts.csv', index=False); print(cand.to_string(index=False)); print(link)
