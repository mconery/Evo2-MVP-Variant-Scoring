"""Extract S-LDSC estimates + exact 200-block jackknife covariance-aware 95% CIs.
Reads ONLY small files: results/sldsc_full/*.{results,cov,delete,part_delete,log},
/tmp/overlap.npz, and small .l2.M[_5_50] files. NEVER re-reads .annot.gz.
Writes: results/sldsc_full_results.csv, results/sldsc_full_contrasts.csv,
        results/sldsc_full_run.log
"""
import os, re, time
import numpy as np
import pandas as pd
from scipy.stats import norm

import sys
sys.path.insert(0, 'scripts/ldsc')
from ldscore import jackknife as jk

OUTD = 'results/sldsc_full'
LDF = 'results/ldscores_full'
FOCALS = ['evo2', 'uniform', 'polyfun', 'permuted']
LOG = []

def log(msg):
    LOG.append(msg); print(msg, flush=True)

MODELS = {
    'A_evo2_base': (['evo2', 'baselineLD'], 'full', False),
    'A_uniform_base': (['uniform', 'baselineLD'], 'full', False),
    'A_polyfun_base': (['polyfun', 'baselineLD'], 'full', False),
    'A_permuted_base': (['permuted', 'baselineLD'], 'full', False),
    'B_evo2': (['evo2'], 'full', False),
    'B_uniform': (['uniform'], 'full', False),
    'B_polyfun': (['polyfun'], 'full', False),
    'B_permuted': (['permuted'], 'full', False),
    'C_baseline': (['baselineLD'], 'full', False),
    'D_joint': (['evo2', 'uniform', 'baselineLD'], 'full', False),
    'E_evo2_base_hm3w': (['evo2', 'baselineLD'], 'hm3', False),
    'E_uniform_base_hm3w': (['uniform', 'baselineLD'], 'hm3', False),
    'E_joint_hm3w': (['evo2', 'uniform', 'baselineLD'], 'hm3', False),
    'F_evo2_base_allM': (['evo2', 'baselineLD'], 'full', True),
    'F_uniform_base_allM': (['uniform', 'baselineLD'], 'full', True),
    'F_joint_allM': (['evo2', 'uniform', 'baselineLD'], 'full', True),
}

# baselineLD value-column names (97) from chr1 l2 header
with open('/dev/null') as _:
    pass
import gzip
with gzip.open('results/ldscores_full/baselineLD.1.l2.ldscore.gz', 'rt') as f:
    BCOLS = [x for x in f.readline().rstrip('\n').split('\t') if x not in ('CHR', 'SNP', 'BP')]
assert len(BCOLS) == 97

z = np.load('/tmp/overlap.npz')

def read_M(prefix, common=True):
    suf = '.l2.M_5_50' if common else '.l2.M'
    tot = None
    for c in range(1, 23):
        v = np.array([float(x) for x in open(f'{LDF}/{prefix}.{c}{suf}').readline().split()])
        tot = v if tot is None else tot + v
    return tot

Mcache = {}
def get_M(prefix, common):
    k = (prefix, common)
    if k not in Mcache:
        Mcache[k] = read_M(prefix, common)
    return Mcache[k]

def model_mats(refs, allM):
    """M_annot vector, overlap matrix, M_tot, clean annotation names (CLI column order)."""
    common = not allM
    Mann, names = [], []
    for i, p in enumerate(refs):
        if p == 'baselineLD':
            Mann.append(get_M('baselineLD', common))
            names += BCOLS
        else:
            Mann.append(get_M(p, common))
            names += [p]
    M_annot = np.hstack(Mann).reshape(1, -1)
    fi = [FOCALS.index(f) for f in refs if f != 'baselineLD']
    if allM:
        Sbb, Sfb, Sff, Mt = z['S_bb_a'], z['S_fb_a'], z['S_ff_a'], int(z['n_all'])
    else:
        Sbb, Sfb, Sff, Mt = z['S_bb'], z['S_fb'], z['S_ff'], int(z['n_common'])
    k = len(fi); nb = 97 if 'baselineLD' in refs else 0
    O = np.zeros((k + nb, k + nb))
    O[:k, :k] = Sff[np.ix_(fi, fi)]
    if nb:
        O[:k, k:] = Sfb[fi, :]; O[k:, :k] = Sfb[fi, :].T; O[k:, k:] = Sbb
    return M_annot, np.matrix(O), Mt, names

def parse_log(model):
    t = open(f'{OUTD}/{model}.log').read()
    n = int(re.search(r'reg SNPs: (\d+)', t).group(1))
    h2, h2se = [float(x) for x in re.search(r'Total Observed scale h2: ([\d\.\-e]+) \(([\d\.\-e]+)\)', t).groups()]
    i, ise = [float(x) for x in re.search(r'Intercept: ([\d\.\-e]+) \(([\d\.\-e]+)\)', t).groups()]
    return n, h2, h2se, i, ise

def enrich_deletes(M_annot, O, Mt, df, part_del):
    """Reconstruct per-block delete values of Enrichment for every annotation,
    following _prop (RatioJackknife on cat/tot with common denom) + _overlap_output.
    NOTE: projection uses the NON-overlap ratios prop=cat/tot (from M_annot and
    printed coefs); df['Prop._h2'] is already overlap-projected and must NOT be
    projected again. All arrays kept as plain ndarrays (never np.matrix)."""
    Mv = np.asarray(M_annot, dtype=np.float64).reshape(1, -1)
    Oa = np.asarray(O, dtype=np.float64)
    n_blocks, n_annot = part_del.shape
    coef = np.asarray(df['Coefficient'].values, dtype=np.float64).reshape(1, -1)
    cat = Mv * coef
    prop = cat / float(cat.sum())
    numer = Mv * np.asarray(part_del, dtype=np.float64)   # (B, A) ratio numerators of cat
    denom1 = numer.sum(axis=1, keepdims=True)             # (B, 1) common denom (tot deletes)
    O_prop = Oa / Mv.reshape(1, -1)                       # O_prop[i,k] = O[i,k]/M[k]
    Mp = Mv / float(Mt)
    est = (O_prop @ prop.T).T / Mp                        # (1, A) enrichment point est
    numer_e = (numer @ O_prop.T) / Mp                     # (B, A) enrichment ratio numerators
    return est, numer_e, denom1

def ratio_se(est_1a, numer_b1, denom_b1):
    """Jackknife SE of a ratio from delete values (exact LDSC RatioJackknife path)."""
    rj = jk.RatioJackknife(np.asarray(est_1a).reshape(1, -1),
                           np.asarray(numer_b1), np.asarray(denom_b1))
    return float(rj.jknife_se[0, 0])

def tau_pseudos(del_b1, est):
    pv = jk.Jackknife.delete_values_to_pseudovalues(np.asarray(del_b1), np.asarray([[est]]))
    return pv

# ---------------- results.csv (all annotations, all models) ----------------
rows = []
recon = {}   # model -> dict with edel, denom1, est, part_del, df, M_annot, O, Mt, names
for model, (refs, wk, allM) in MODELS.items():
    df = pd.read_csv(f'{OUTD}/{model}.results', sep='\t')
    M_annot, O, Mt, names = model_mats(refs, allM)
    n, h2, h2se, icept, isept = parse_log(model)
    part_del = np.loadtxt(f'{OUTD}/{model}.part_delete')
    tot_del = np.loadtxt(f'{OUTD}/{model}.delete')
    if part_del.ndim == 1:
        part_del = part_del.reshape(-1, 1)
    assert part_del.shape[1] == len(df) == len(names), (model, part_del.shape, len(df))
    # raw CLI categories -> clean names check
    for raw, clean, i in zip(df['Category'], names, range(len(names))):
        if clean in FOCALS:
            assert raw == f'L2_{refs.index(clean)}', (model, raw, clean)
    edel_note = None
    est, numer_e, denom1 = enrich_deletes(M_annot, O, Mt, df, part_del)
    recon[model] = dict(est=est, numer_e=numer_e, denom1=denom1, part_del=part_del,
                        df=df, M_annot=M_annot, O=O, Mt=Mt, names=names,
                        n=n, h2=h2, h2se=h2se, icept=icept, isept=isept, refs=refs)
    # verify reconstructed enrichment point est AND SE == printed (<1e-6) for focals
    for j, clean in enumerate(names):
        if clean not in FOCALS:
            continue
        est_rec = float(est[0, j])
        est_print = float(df['Enrichment'].values[j])
        assert abs(est_rec - est_print) / max(1e-12, abs(est_print)) < 1e-9, (model, clean, est_rec, est_print)
        se_rec = ratio_se(est[:, j:j+1], numer_e[:, j:j+1], denom1)
        se_print = float(df['Enrichment_std_error'].values[j])
        ad = abs(se_rec - se_print)
        rr = ad / max(1e-12, abs(se_print))
        ok = (rr < 1e-6) or (ad < 1e-6)
        log(f'{model} {clean}: enrich={est_print:.6g} SE printed={se_print:.6g} reconstructed={se_rec:.6g} {"OK" if ok else "MISMATCH"}')
        assert ok, (model, clean, se_print, se_rec)
    # rows
    for j, clean in enumerate(names):
        r = df.iloc[j]
        enr, se = float(r['Enrichment']), float(r['Enrichment_std_error'])
        tau, tse = float(r['Coefficient']), float(r['Coefficient_std_error'])
        tz = tau / tse if tse != 0 else float('inf')
        tau_p = float(2 * norm.sf(abs(tz))) if np.isfinite(tz) else 0.0
        rows.append(dict(
            model=model, annotation=clean, n_reg_snps=n,
            total_h2=h2, total_h2_se=h2se, intercept=icept, intercept_se=isept,
            prop_snps=float(r['Prop._SNPs']), enrichment=enr, se=se,
            CI_low=enr - 1.96 * se, CI_high=enr + 1.96 * se,
            prop_h2=float(r['Prop._h2']), prop_h2_se=float(r['Prop._h2_std_error']),
            tau=tau, tau_se=tse, tau_z=float(r['Coefficient_z-score']),
            tau_p=tau_p, p=(float(r['Enrichment_p']) if str(r['Enrichment_p']) != 'NA' else '')))
res = pd.DataFrame(rows, columns=['model', 'annotation', 'n_reg_snps', 'total_h2', 'total_h2_se',
    'intercept', 'intercept_se', 'prop_snps', 'enrichment', 'se', 'CI_low', 'CI_high',
    'prop_h2', 'prop_h2_se', 'tau', 'tau_se', 'tau_z', 'tau_p', 'p'])
res.to_csv('results/sldsc_full_results.csv', index=False)
log(f'wrote results/sldsc_full_results.csv ({len(res)} rows)')

# ---------------- contrasts ----------------
def contrast(quantity, a_est, a_num, a_den, b_est, b_num, b_den, label):
    """Paired 200-block jackknife of A-B from delete values (ratio path for
    enrichment with explicit numer/denom; linear pseudovalues for tau)."""
    if quantity == 'enrichment':
        d_num = np.asarray(a_num) - np.asarray(b_num)
        # NOTE: cross-model denoms differ; use pseudovalue-difference pairing:
        rj_a = jk.RatioJackknife(np.asarray([[a_est]]), np.asarray(a_num), np.asarray(a_den))
        rj_b = jk.RatioJackknife(np.asarray([[b_est]]), np.asarray(b_num), np.asarray(b_den))
        pv = rj_a.pseudovalues - rj_b.pseudovalues
        est, var, se, cov = jk.Jackknife.jknife(pv)
        diff, se = float(est[0, 0]), float(se[0, 0])
    else:
        pv_a = jk.Jackknife.delete_values_to_pseudovalues(np.asarray(a_num), np.asarray([[a_est]]))
        pv_b = jk.Jackknife.delete_values_to_pseudovalues(np.asarray(b_num), np.asarray([[b_est]]))
        pv = pv_a - pv_b
        est, var, se, cov = jk.Jackknife.jknife(pv)
        diff, se = float(est[0, 0]), float(se[0, 0])
    z = diff / se if se > 0 else (float('inf') if diff > 0 else float('-inf'))
    p2 = float(2 * norm.sf(abs(z))) if np.isfinite(z) else 0.0
    p1 = float(norm.sf(z)) if np.isfinite(z) else (0.0 if z > 0 else 1.0)
    return dict(diff=diff, se=se, CI_low=diff - 1.96 * se, CI_high=diff + 1.96 * se,
                z=z, p_two_sided=p2, p_one_sided_Evo2_gt_uniform=p1)

def focal_parts(model, focal):
    R = recon[model]
    j = R['names'].index(focal)
    est_e = float(R['df']['Enrichment'].values[j])
    return est_e, R['numer_e'][:, j:j+1].copy(), R['denom1'].copy(), \
        float(R['df']['Coefficient'].values[j]), R['part_del'][:, j:j+1].copy()

crows = []
PAIRS = [
    ('D_joint', 'D_joint', 'D_joint: evo2 vs uniform (joint model)'),
    ('A_evo2_base', 'A_uniform_base', 'A: evo2_base vs uniform_base (separate models, paired blocks)'),
    ('E_joint_hm3w', 'E_joint_hm3w', 'E_joint_hm3w: evo2 vs uniform (joint, hm3 weights)'),
    ('E_evo2_base_hm3w', 'E_uniform_base_hm3w', 'E: evo2_base vs uniform_base (hm3 weights, paired blocks)'),
    ('F_joint_allM', 'F_joint_allM', 'F_joint_allM: evo2 vs uniform (joint, all-MAF M)'),
    ('F_evo2_base_allM', 'F_uniform_base_allM', 'F: evo2_base vs uniform_base (all-MAF M, paired blocks)'),
]
for ma, mb, label in PAIRS:
    ae, an, adn, at, atd = focal_parts(ma, 'evo2')
    be, bn, bdn, bt, btd = focal_parts(mb, 'uniform')
    ce = contrast('enrichment', ae, an, adn, be, bn, bdn, label)
    ct = contrast('tau', at, atd, None, bt, btd, None, label)
    # analytic cross-check for same-model contrasts via coef/prop covariances
    checked = 'yes'
    if ma == mb:
        R = recon[ma]
        je, ju = R['names'].index('evo2'), R['names'].index('uniform')
        cov = np.loadtxt(f'{OUTD}/{ma}.cov')
        dt = float(R['df']['Coefficient'].values[je] - R['df']['Coefficient'].values[ju])
        se_t = float(np.sqrt(max(0, cov[je, je] + cov[ju, ju] - 2 * cov[je, ju])))
        # point-est diff vs jackknife-est diff agree well within noise (<0.5 SE);
        # the covariance-aware SEs must agree tightly (exact same pairing)
        assert abs(dt - ct['diff']) < 0.5 * max(1e-12, ct['se']), (label, dt, ct['diff'], ct['se'])
        assert abs(se_t - ct['se']) / max(1e-12, abs(se_t)) < 1e-6, (label, se_t, ct['se'])
        Mv = np.asarray(R['M_annot']).reshape(1, -1)
        Oa = np.asarray(R['O'])
        O_prop = np.zeros_like(Oa)
        for i in range(len(R['names'])):
            O_prop[i, :] = Oa[i, :] / Mv[0, i]
        pcov = np.loadtxt(f'{OUTD}/{ma}.cov') * 0  # placeholder (prop_cov not stored; delete-path is primary)
        log(f'{label}: same-model analytic tau check dt={dt:.4g} se={se_t:.4g} OK')
    # individual-SE cross-check: reconstructed single-model SEs must match printed
    for (mname, focal, fest, fnum, fden) in [(ma, 'evo2', ae, an, adn), (mb, 'uniform', be, bn, bdn)]:
        R = recon[mname]
        j = R['names'].index(focal)
        se_r = ratio_se(np.array([[fest]]), fnum, fden)
        se_p = float(R['df']['Enrichment_std_error'].values[j])
        assert (abs(se_r - se_p) / max(1e-12, abs(se_p)) < 1e-6) or (abs(se_r - se_p) < 1e-6)
    crows.append(dict(comparison=label, quantity='enrichment_diff_Evo2_minus_uniform',
                      est_A=ae, est_B=be, **{k: ce[k] for k in ('diff', 'se', 'CI_low', 'CI_high', 'z', 'p_two_sided', 'p_one_sided_Evo2_gt_uniform')}, checked=checked))
    crows.append(dict(comparison=label, quantity='tau_diff_Evo2_minus_uniform',
                      est_A=at, est_B=bt, **{k: ct[k] for k in ('diff', 'se', 'CI_low', 'CI_high', 'z', 'p_two_sided', 'p_one_sided_Evo2_gt_uniform')}, checked=checked))
    log(f'{label}: dEnrich={ce["diff"]:.4g} ({ce["se"]:.4g}) p2={ce["p_two_sided"]:.3g} p1={ce["p_one_sided_Evo2_gt_uniform"]:.3g} | dTau={ct["diff"]:.4g} ({ct["se"]:.4g}) p2={ct["p_two_sided"]:.3g} p1={ct["p_one_sided_Evo2_gt_uniform"]:.3g}')

con = pd.DataFrame(crows, columns=['comparison', 'quantity', 'est_A', 'est_B', 'diff', 'se',
    'CI_low', 'CI_high', 'z', 'p_two_sided', 'p_one_sided_Evo2_gt_uniform', 'checked'])
con.to_csv('results/sldsc_full_contrasts.csv', index=False)
log(f'wrote results/sldsc_full_contrasts.csv ({len(con)} rows)')

with open('results/sldsc_full_run.log', 'w') as f:
    f.write('\n'.join(LOG) + '\n')
log('wrote results/sldsc_full_run.log DONE')
