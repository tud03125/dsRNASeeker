#!/usr/bin/env python3
"""Additional analyses for the dsRNASeeker manuscript (December 2026).

Everything is computed from processed files already in the repository.
No alignment, structure prediction or label generation is repeated.

  Table S10  realized ADPS weights for each benchmark and radius
  Table S11  score ablation on the three principal benchmarks
  Table S12  genomically inverted candidates only, ADPS and supervised model recomputed
  Table S13  ADAR1-deficient cohort GSE293278

Usage:  python additional_analyses.py --repo <repo root> --out <output folder>
"""
import argparse, importlib.util, json, sys
from pathlib import Path
import numpy as np, pandas as pd
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, roc_auc_score
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

F = ['orientation_adps', 'annotation_adps', 'case_expression_adps', 'energy_adps',
     'interface_adps', 'case_editing_adps', 'RI_adps']
STUDIES = [('FLAG_308489', 'FLAG-ZBP1', 1000), ('J2_244103', 'J2', 1000), ('Z22_184962', 'Z22', 5000)]
SEED, B = 20261114, 5000


def load_repo_analysis(repo):
    spec = importlib.util.spec_from_file_location(
        'repo_analyze', repo / 'reproduce_manuscript/benchmark_sensitivity/scripts/01_analyze.py')
    mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
    return mod


def gate(d):
    go = d.genomic_orientation.astype(str).str.lower().eq('inverted') | \
         d.transcript_orientation.astype(str).str.lower().eq('inverted')
    return go & d.annotation_adps.eq(1) & d.case_expression_adps.eq(1)


def adaptive(d, cols, G):
    """Median-separation weights (modules/priority.py rule) restricted to `cols`."""
    Z = d[cols].apply(pd.to_numeric, errors='coerce').fillna(0).clip(0, 1)
    if G.sum() == 0 or (~G).sum() == 0:
        sep = {c: 0.0 for c in cols}
    else:
        sep = {c: max(0.0, float(Z.loc[G, c].median() - Z.loc[~G, c].median())) for c in cols}
    tot = sum(sep.values())
    w = {c: (sep[c] / tot if tot > 0 else 1 / len(cols)) for c in cols}
    return sum(w[c] * Z[c] for c in cols), w, ('median_separation' if tot > 0 else 'uniform_fallback')


def p_at_k(y, s, k):
    """Tie-aware expected precision among the top k (same rule as 01_analyze.py)."""
    if k > len(y):
        return np.nan
    cut = np.sort(s)[-k]; hi = s > cut; tie = s == cut
    slots = k - int(hi.sum())
    return (int(y[hi].sum()) + slots * int(y[tie].sum()) / int(tie.sum())) / k


def class_balanced(y):
    y = pd.Series(y).astype(int).reset_index(drop=True); c = y.value_counts()
    if len(c) < 2:
        return np.ones(len(y))
    w = y.map({k: 1.0 / (len(c) * c[k]) for k in c.index}).to_numpy(float)
    return w / w.mean()


def oof_logistic(d, folds):
    """Fixed L2 logistic regression (C=1, class-balanced), held-out predictions on given folds."""
    out = np.full(len(d), np.nan); X = d[F].apply(pd.to_numeric, errors='coerce'); y = d.label.astype(int)
    for f in sorted(set(folds)):
        tr, te = (folds != f), (folds == f)
        if y[tr].nunique() < 2:
            continue
        m = Pipeline([('imputer', SimpleImputer(strategy='median')), ('scaler', StandardScaler()),
                      ('logistic', LogisticRegression(penalty='l2', solver='lbfgs', C=1.0, max_iter=20000, tol=1e-7))])
        m.fit(X[tr], y[tr], logistic__sample_weight=class_balanced(y[tr]))
        out[te] = m.predict_proba(X[te])[:, 1]
    return out


def main():
    a = argparse.ArgumentParser(); a.add_argument('--repo', type=Path, required=True); a.add_argument('--out', type=Path, required=True)
    q = a.parse_args(); q.out.mkdir(parents=True, exist_ok=True)
    R = q.repo; BS = R / 'reproduce_manuscript/benchmark_sensitivity'
    ra = load_repo_analysis(R)
    sys.path.insert(0, str(R))
    from modules.priority import add_adaptive_priority_score
    prov = {(p['study'], p['radius_bp']): p for p in json.loads((BS / '02_radius/SOURCE_PROVENANCE.json').read_text())}
    t2a = pd.read_csv(BS / 'tables/Table2A.csv').set_index(['study', 'method'])

    # ---------- Table S10: realized weights at every radius ----------
    rows = []
    for _, name, _ in STUDIES:
        for rad in (1000, 2000, 5000):
            d = pd.read_csv(BS / f'02_radius/inputs/{name}_{rad}.csv.gz')
            G = gate(d); s, w, src = adaptive(d, F, G)
            assert np.allclose(s, d.adaptive_priority_score, atol=1e-12), (name, rad)
            lab = d[d.label.notna()]
            rows.append(dict(benchmark=name, radius_bp=rad, candidates=len(d), reference_group_n=int(G.sum()),
                             weight_source=src, **{c.replace('_adps', ''): w[c] for c in F},
                             labeled_positive=int(lab.label.eq(1).sum()), labeled_negative=int(lab.label.eq(0).sum()),
                             distinct_ADPS_among_labeled=int(lab.adaptive_priority_score.nunique())))
    S10 = pd.DataFrame(rows); S10.to_csv(q.out / 'TableS10_ADPS_weights.csv', index=False)
    print('Table S10\n', S10.round(3).to_string(index=False))

    # ---------- Table S11: ablation on the principal benchmarks ----------
    models = [('TE expression only', 1), ('Structure only (energetics + interface)', 2),
              ('TE expression + structure', 3), ('Equal-weight mean, seven channels', 7), ('ADPS', 7),
              ('ADPS without A-to-I editing', 6), ('ADPS without structural channels', 5),
              ('Supervised ML (held-out)', 7)]
    rows = []; S12 = []; keep = {}
    for i, (study, name, rad) in enumerate(STUDIES):
        full = pd.read_csv(BS / f'01_benchmarks/inputs/{study}.csv.gz')
        radius = pd.read_csv(BS / f'02_radius/inputs/{name}_{rad}.csv.gz')[['pair_id', 'transcript_orientation', 'adaptive_priority_score']]
        full = full.merge(radius, on='pair_id', validate='one_to_one')
        assert np.allclose(full.ADPS, full.adaptive_priority_score, atol=1e-12)
        full['connected_group'] = ra.groups(full)
        G = gate(full)
        sc = {}
        sc['TE expression only'] = full.case_expression_adps.astype(float)
        sc['Structure only (energetics + interface)'] = full[['energy_adps', 'interface_adps']].mean(axis=1)
        sc['TE expression + structure'] = full[['case_expression_adps', 'energy_adps', 'interface_adps']].mean(axis=1)
        sc['Equal-weight mean, seven channels'] = full[F].mean(axis=1)
        sc['ADPS'] = full.ADPS
        sc['ADPS without A-to-I editing'], w_noedit, _ = adaptive(full, [c for c in F if c != 'case_editing_adps'], G)
        sc['ADPS without structural channels'], w_nostruct, _ = adaptive(full, [c for c in F if c not in ('energy_adps', 'interface_adps')], G)
        sc['Supervised ML (held-out)'] = full.Supervised
        for k, v in sc.items():
            full['M::' + k] = v
        d = full[full.label.isin([0, 1])].copy(); y = d.label.to_numpy(int); prev = y.mean()
        cols = ['M::' + m for m, _ in models]
        Gn, V, boot = ra.resample(d, cols, 'connected_group', B, SEED + i * 10 + 0)
        ci_adps = np.quantile(boot['M::ADPS'], [.025, .975], axis=0)
        ref = t2a.loc[(study, 'ADPS')]
        assert np.allclose([ci_adps[0, 0], ci_adps[1, 0], ci_adps[0, 1], ci_adps[1, 1]],
                           ref[['AP_CI_low', 'AP_CI_high', 'AUC_CI_low', 'AUC_CI_high']].astype(float), atol=1e-9), 'CI differs from Table 2A'
        base = np.array([average_precision_score(y, d['M::ADPS']), roc_auc_score(y, d['M::ADPS'])])
        for m, nch in models:
            s = d['M::' + m].to_numpy(float)
            est = np.array([average_precision_score(y, s), roc_auc_score(y, s)])
            ci = np.quantile(boot['M::' + m], [.025, .975], axis=0)
            dl = boot['M::' + m] - boot['M::ADPS']; dci = np.quantile(dl, [.025, .975], axis=0)
            rows.append(dict(benchmark=name, model=m, channels=nch, positive=int(y.sum()), negative=int(len(y) - y.sum()),
                             prevalence=prev, AP=est[0], AP_CI_low=ci[0, 0], AP_CI_high=ci[1, 0], AP_minus_prevalence=est[0] - prev,
                             ROC_AUC=est[1], AUC_CI_low=ci[0, 1], AUC_CI_high=ci[1, 1],
                             dAP_vs_ADPS=est[0] - base[0], dAP_CI_low=dci[0, 0], dAP_CI_high=dci[1, 0],
                             dAUC_vs_ADPS=est[1] - base[1], dAUC_CI_low=dci[0, 1], dAUC_CI_high=dci[1, 1],
                             P_at_10=p_at_k(y, s, 10), P_at_20=p_at_k(y, s, 20), P_at_50=p_at_k(y, s, 50),
                             distinct_scores=int(pd.Series(s).nunique()), groups=Gn, valid_resamples=V))
        keep[study] = d

        # ---------- Table S12: genomically inverted candidates only, recomputed ----------
        p = prov[(name, rad)]
        si = pd.read_csv(BS / f'02_radius/scoring_inputs/{name}_{rad}.csv.gz')
        M = add_adaptive_priority_score(si, case=p['case'], control=p['control'], annotation_policy=p['annotation_policy'])
        chk = M[['pair_id', 'adaptive_priority_score'] + F].merge(full[['pair_id', 'ADPS'] + F], on='pair_id', suffixes=('', '_stored'), validate='one_to_one')
        assert np.allclose(chk.adaptive_priority_score, chk.ADPS, atol=1e-9), 'repository scoring replay differs'
        assert all(np.allclose(chk[c], chk[c + '_stored'], atol=1e-9) for c in F)
        pred = pd.read_csv(BS / f'02_radius/predictions/{name}_{rad}.csv.gz')[['pair_id', 'fold', 'full_N50_ML']]
        lab_full = M.merge(full[['pair_id', 'label', 'genomic_orientation']].rename(columns={'genomic_orientation': 'go'}), on='pair_id').merge(pred, on='pair_id')
        lab_full = lab_full[lab_full.label.isin([0, 1])].reset_index(drop=True)
        refit = oof_logistic(lab_full, lab_full.fold.to_numpy())
        max_dev = float(np.abs(refit - lab_full.full_N50_ML).max())
        assert max_dev < 1e-6, f'supervised replay differs: {max_dev}'
        inv = si[si.genomic_orientation.astype(str).str.lower().eq('inverted')].copy()
        Mi = add_adaptive_priority_score(inv, case=p['case'], control=p['control'], annotation_policy=p['annotation_policy'])
        wi = {c.replace('_adps', ''): float(Mi[f'adaptive_weight_{c}'].iloc[0]) for c in F}
        li = Mi.merge(full[['pair_id', 'label']], on='pair_id').merge(pred[['pair_id', 'fold']], on='pair_id')
        li = li[li.label.isin([0, 1])].reset_index(drop=True); yi = li.label.to_numpy(int)
        sup_i = oof_logistic(li, li.fold.to_numpy())
        allrow = full[full.label.isin([0, 1])]
        for subset, n_c, yy, s_adps, s_sup, wts, refg in [
            ('All candidates (as published)', len(full), allrow.label.to_numpy(int), allrow.ADPS.to_numpy(float), allrow.Supervised.to_numpy(float),
             {c.replace('_adps', ''): float(M[f'adaptive_weight_{c}'].iloc[0]) for c in F}, int(M.adaptive_gate_positive_n.iloc[0])),
            ('Genomically inverted only, recomputed', len(inv), yi, li.adaptive_priority_score.to_numpy(float), sup_i, wi, int(Mi.adaptive_gate_positive_n.iloc[0]))]:
            ok = np.isfinite(s_sup)
            S12.append(dict(benchmark=name, radius_bp=rad, subset=subset, candidates=n_c, reference_group_n=refg,
                            positive=int(yy.sum()), negative=int(len(yy) - yy.sum()), prevalence=yy.mean(),
                            ADPS_AP=average_precision_score(yy, s_adps), ADPS_ROC_AUC=roc_auc_score(yy, s_adps),
                            Supervised_AP=average_precision_score(yy[ok], s_sup[ok]) if len(set(yy[ok])) == 2 else np.nan,
                            Supervised_ROC_AUC=roc_auc_score(yy[ok], s_sup[ok]) if len(set(yy[ok])) == 2 else np.nan,
                            supervised_scored_n=int(ok.sum()), **{'w_' + k: v for k, v in wts.items()}))
        print(study, 'supervised replay max deviation', max_dev, '| direct candidates', len(full) - len(inv))
    S11 = pd.DataFrame(rows); S11.to_csv(q.out / 'TableS11_score_ablation.csv', index=False)
    S12 = pd.DataFrame(S12); S12.to_csv(q.out / 'TableS12_genomic_inverted_recomputed.csv', index=False)
    pd.set_option('display.width', 250); pd.set_option('display.max_columns', 40)
    print('\nTable S11\n', S11[['benchmark', 'model', 'AP', 'AP_CI_low', 'AP_CI_high', 'ROC_AUC', 'AUC_CI_low', 'AUC_CI_high',
                               'dAP_vs_ADPS', 'dAP_CI_low', 'dAP_CI_high', 'dAUC_vs_ADPS', 'dAUC_CI_low', 'dAUC_CI_high',
                               'P_at_10', 'P_at_20', 'P_at_50', 'distinct_scores']].round(3).to_string(index=False))
    print('\nTable S12\n', S12.round(3).to_string(index=False))

    # ---------- Table S13: ADAR1-deficient cohort ----------
    root = R / 'reproduce_manuscript/input_root'
    d = pd.read_csv(root / 'supervised_input_expanded/GSE293278__frozen_august.audit.tsv', sep='\t')
    oof = pd.read_csv(root / 'supervised_benchmark_expanded/same_study_oof_predictions.csv')
    oof = oof[oof.dataset.eq('GSE293278__frozen_august')]
    print('\nGSE293278 models in archive:', oof.model.value_counts().to_dict())
    lab = d[d.label.isin([0, 1])].copy(); y = lab.label.to_numpy(int)
    lab['Equal-weight mean, seven channels'] = lab[F].mean(axis=1)
    lab['Structure only (energetics + interface)'] = lab[['energy_adps', 'interface_adps']].mean(axis=1)
    sup = oof[oof.model.eq('fixed_l2_raw7')][['pair_id', 'supervised_score']]
    lab = lab.merge(sup, on='pair_id', how='left', validate='one_to_one')
    names = {'adaptive_priority_score': 'ADPS', 'Equal-weight mean, seven channels': 'Equal-weight mean, seven channels',
             'Structure only (energetics + interface)': 'Structure only (energetics + interface)',
             'supervised_score': 'Supervised ML (held-out)', **{c: ra.NAMES[c] for c in F}}
    lab['label'] = lab.label.astype(int)
    cols = [c for c in names if lab[c].notna().all()]
    Gn, V, boot = ra.resample(lab, cols, 'group_id', B, SEED + 90)
    G = gate(d.assign(transcript_orientation='unknown', genomic_orientation=np.where(d.orientation_adps > 0, 'inverted', 'direct')))
    rows = []
    for c in cols:
        s = lab[c].to_numpy(float); ci = np.quantile(boot[c], [.025, .975], axis=0)
        rows.append(dict(cohort='GSE293278', score=names[c], candidates=len(d), positive=int(y.sum()), negative=int(len(y) - y.sum()), prevalence=y.mean(),
                         AP=average_precision_score(y, s), AP_CI_low=ci[0, 0], AP_CI_high=ci[1, 0],
                         ROC_AUC=roc_auc_score(y, s), AUC_CI_low=ci[0, 1], AUC_CI_high=ci[1, 1],
                         distinct_scores=int(pd.Series(s).nunique()), groups=Gn, valid_resamples=V))
    S13 = pd.DataFrame(rows); S13.to_csv(q.out / 'TableS13_GSE293278.csv', index=False)
    print('\nTable S13\n', S13.round(3).to_string(index=False))
    print('candidates with both arms up in case:', int(d.case_expression_adps.eq(1).sum()), '| any expression support:', int(d.case_expression_adps.gt(0).sum()),
          '| ADPS equals equal-weight mean:', bool(np.allclose(d.adaptive_priority_score, d[F].mean(axis=1))))


if __name__ == '__main__':
    main()
