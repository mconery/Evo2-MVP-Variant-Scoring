"""Single in-memory pass: all 16 full-panel S-LDSC models with LDSC's exact
Hsq + _overlap_output math. NO .npy/.npz cache files (large arrays stay in RAM).

Usage: OPENBLAS_NUM_THREADS=4 .venv/bin/python scripts/run_all_sldsc_inmem.py
Writes: results/sldsc_full/*.{results,cov,delete,part_delete,log} (small text),
        /tmp/overlap.npz (small 101x101 matrices), logs/sldsc_full_commands.txt
Verifies B_evo2 + C_baseline vs /tmp/{B_evo2_cli,C_baseline_cli}.results (<1e-7).
"""
import os, sys, time, gzip
import numpy as np
import pandas as pd

sys.path.insert(0, 'scripts/ldsc')
from ldscore import parse as ps
from ldscore import regressions as reg

LDF = 'results/ldscores_full'
ANNF = 'results/annotations_full'
BASE_ANN = 'files/baselineLD_v2.2_annot/baselineLD.'
FRQ = 'files/frq/1000G_Phase3_frq/1000G.EUR.QC.'
SS = 'results/gwas_full_munged.sumstats.gz'
HM3W = 'files/weights_hm3/1000G_Phase3_weights_hm3_no_MHC/weights.hm3_noMHC.'
OUTD = 'results/sldsc_full'
FOCALS = ['evo2', 'uniform', 'polyfun', 'permuted']
NCHR = 22
T0 = time.time()
def log(msg):
    print(f'[{time.time()-T0:7.1f}s] {msg}', flush=True)

os.makedirs(OUTD, exist_ok=True)

# ---- 1) baselineLD LD scores (float32 in RAM) ----
log('reading baselineLD l2 (22 chr)...')
snps_list, base_list = [], []
bcols = None
for c in range(1, NCHR + 1):
    df = pd.read_csv(f'{LDF}/baselineLD.{c}.l2.ldscore.gz', sep='\t', engine='c')
    if bcols is None:
        bcols = [x for x in df.columns if x not in ('CHR', 'SNP', 'BP')]
    assert [x for x in df.columns if x not in ('CHR', 'SNP', 'BP')] == bcols
    snps_list.append(df['SNP'].values)
    base_list.append(df[bcols].values.astype(np.float64))
    time.sleep(0.05)
base_snps = np.concatenate(snps_list); del snps_list
base_ld = np.concatenate(base_list, axis=0); del base_list
n = len(base_snps)
assert n == 6908835, n
assert len(bcols) == 97
log(f'baselineLD {base_ld.shape} float64 = {base_ld.nbytes/1e9:.2f} GB')

# ---- 2) sumstats aligned ----
log('reading sumstats...')
ss = ps.sumstats(SS)
assert len(ss) == 6908835, len(ss)
ss = ss.drop_duplicates(subset='SNP')
m = dict(zip(ss['SNP'].values, np.arange(len(ss))))
idx = np.array([m[s] for s in base_snps])
Z = ss['Z'].values[idx].astype(np.float64)
Nv = ss['N'].values[idx].astype(np.float64)
del ss, m, idx
log(f'sumstats aligned; mean chisq={float(np.mean(Z**2)):.4f}')

# ---- 3) weights_full + hm3 weights + focals ----
log('reading weights_full...')
dfw = None
w_list, wsnps = [], []
for c in range(1, NCHR + 1):
    df = pd.read_csv(f'{LDF}/weights_full.{c}.l2.ldscore.gz', sep='\t', engine='c')
    wsnps.append(df['SNP'].values); w_list.append(df.iloc[:, 3].values)
    time.sleep(0.05)
wsnps = np.concatenate(wsnps)
assert (wsnps == base_snps).all()
w_full = np.concatenate(w_list).astype(np.float64); del w_list, wsnps
log('reading hm3 weights...')
hs, hv = [], []
for c in range(1, NCHR + 1):
    df = pd.read_csv(f'{HM3W}{c}.l2.ldscore.gz', sep='\t', engine='c')
    hs.append(df['SNP'].values); hv.append(df['L2'].values)
    time.sleep(0.05)
hsnps = np.concatenate(hs); hw = np.concatenate(hv).astype(np.float64); del hs, hv
hset = dict(zip(hsnps, np.arange(len(hsnps)))); del hsnps
hm3_mask = np.array([s in hset for s in base_snps])
hm3_w = hw[np.array([hset[s] for s in base_snps[hm3_mask]])]
del hset, hw
log(f'hm3 overlap: {int(hm3_mask.sum())} regression SNPs')
log('reading focals...')
foc = {}
for f in FOCALS:
    fl, sl = [], []
    for c in range(1, NCHR + 1):
        df = pd.read_csv(f'{LDF}/{f}.{c}.l2.ldscore.gz', sep='\t', engine='c')
        sl.append(df['SNP'].values)
        fl.append(df.iloc[:, 3].values)
        time.sleep(0.05)
    fsnps = np.concatenate(sl); del sl
    assert (fsnps == base_snps).all(), f
    del fsnps
    foc[f] = np.concatenate(fl).astype(np.float64); del fl
log('focals loaded + SNP order verified')

# ---- 4) M values ----
def read_M(prefix, common=True):
    suf = '.l2.M_5_50' if common else '.l2.M'
    tot = None
    for c in range(1, NCHR + 1):
        v = np.array([float(x) for x in open(f'{LDF}/{prefix}.{c}{suf}').readline().split()])
        tot = v if tot is None else tot + v
    return tot
M = {}
for f in FOCALS + ['baselineLD', 'weights_full']:
    M[f + '_c'] = read_M(f, True)
    M[f + '_a'] = read_M(f, False)
log('M focal common: ' + str({f: float(M[f+'_c'][0]) for f in FOCALS}))

# ---- 5) overlap matrices (common + all-MAF), 101x101 ----
log('building overlap matrices...')
nB = len(bcols)
S_bb = np.zeros((nB, nB)); S_fb = np.zeros((4, nB)); S_ff = np.zeros((4, 4))
S_bb_a = np.zeros((nB, nB)); S_fb_a = np.zeros((4, nB)); S_ff_a = np.zeros((4, 4))
n_common = 0; n_all = 0
for c in range(1, NCHR + 1):
    frq = pd.read_csv(f'{FRQ}{c}.frq', sep=r'\s+', engine='c', usecols=['SNP', 'MAF'])
    maf = frq['MAF'].values
    cmask = (maf > 0.05) & (maf < 0.95)
    n_common += int(cmask.sum()); n_all += len(maf)
    F = []
    for f in FOCALS:
        d = pd.read_csv(f'{ANNF}/{f}.{c}.annot.gz', sep=' ', engine='c', usecols=[4])
        F.append(d.iloc[:, 0].values.astype(np.float64))
        time.sleep(0.05)
    F = np.column_stack(F)
    B = pd.read_csv(f'{BASE_ANN}{c}.annot.gz', sep='\t', engine='c',
                    usecols=list(range(4, 4 + nB))).values.astype(np.float64)
    assert B.shape[1] == nB
    Fc, Bc = F[cmask], B[cmask, :]
    S_bb += Bc.T @ Bc; S_fb += Fc.T @ Bc; S_ff += Fc.T @ Fc
    S_bb_a += B.T @ B; S_fb_a += F.T @ B; S_ff_a += F.T @ F
    del F, B, Fc, Bc, frq, maf, cmask
    time.sleep(0.05)
    if c % 6 == 0:
        log(f'overlap chr{c}/22')
np.savez('/tmp/overlap.npz', S_bb=S_bb, S_fb=S_fb, S_ff=S_ff,
         S_bb_a=S_bb_a, S_fb_a=S_fb_a, S_ff_a=S_ff_a,
         n_common=np.array(n_common), n_all=np.array(n_all))
log(f'overlap done: n_common={n_common} n_all={n_all}; saved /tmp/overlap.npz')

def get_overlap(which_focals, allM=False, with_baseline=True):
    idx = [FOCALS.index(f) for f in which_focals]
    if allM:
        Sbb, Sfb, Sff, Mt = S_bb_a, S_fb_a, S_ff_a, n_all
    else:
        Sbb, Sfb, Sff, Mt = S_bb, S_fb, S_ff, n_common
    k = len(idx)
    nb = nB if with_baseline else 0
    O = np.zeros((k + nb, k + nb))
    O[:k, :k] = Sff[np.ix_(idx, idx)]
    if with_baseline:
        O[:k, k:] = Sfb[idx, :]
        O[k:, :k] = Sfb[idx, :].T
        O[k:, k:] = Sbb
    return np.matrix(O), Mt

# ---- 6) run all 16 models ----
# (already float64: bit-identical to CLI's float64 parse)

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

def run_model(name, ref_prefixes, w_kind='full', allM=False):
    t0 = time.time()
    cols, mats, Mann = [], [], []
    key = 'a' if allM else 'c'
    for i, p in enumerate(ref_prefixes):
        if p == 'baselineLD':
            mats.append(base_ld)
            cols += [c + f'_{i}' for c in bcols]
            Mann.append(M['baselineLD_' + key])
        else:
            mats.append(foc[p].reshape(-1, 1))
            cols += [f'L2_{i}']
            Mann.append(M[p + '_' + key])
    X = np.hstack(mats); del mats
    M_annot = np.hstack(Mann).reshape(1, -1); del Mann
    # exact zero-variance check (zero-copy, C-speed)
    ii = (np.ptp(X, axis=0) == 0)
    assert not ii.all()
    if ii.any():
        keep = ~ii
        X = X[:, keep]
        M_annot = M_annot[:, keep]
        cols = [c for c, k in zip(cols, keep) if k]
    n_annot = X.shape[1]
    if w_kind == 'full':
        w = w_full
        Xw, Zw, Nw = X, Z, Nv
    else:
        Xw, Zw, Nw = X[hm3_mask], Z[hm3_mask], Nv[hm3_mask]
        w = hm3_w
    n_snp = Xw.shape[0]
    n_blocks = min(n_snp, 200)
    s = lambda a: np.asarray(a).reshape((n_snp, 1))
    chisq = s(Zw ** 2)
    old_weights = False; twostep = None; chisq_max = None
    if n_annot == 1:
        twostep = 30
    else:
        old_weights = True
        chisq_max = max(0.001 * Nw.max(), 80)
    if chisq_max is not None:
        keep = np.ravel(chisq < chisq_max)
        removed = n_snp - int(keep.sum())
        Xw, Zw, Nw, w = Xw[keep], Zw[keep], Nw[keep], w[keep]
        n_snp = int(keep.sum())  # update BEFORE reshape (LDSC late-binding s(); matches estimate_h2 exactly)
        chisq = s(Zw ** 2)
    else:
        removed = 0
    hsqhat = reg.Hsq(chisq, Xw, s(w), s(Nw), M_annot, n_blocks=n_blocks,
                     intercept=None, twostep=twostep, old_weights=old_weights)
    np.savetxt(f'{OUTD}/{name}.cov', hsqhat.coef_cov)
    np.savetxt(f'{OUTD}/{name}.delete', hsqhat.tot_delete_values)
    np.savetxt(f'{OUTD}/{name}.part_delete', hsqhat.part_delete_values)
    focals_in = [p for p in ref_prefixes if p != 'baselineLD']
    O, Mt = get_overlap(focals_in, allM=allM, with_baseline=('baselineLD' in ref_prefixes))
    df = hsqhat._overlap_output(cols, O, M_annot, Mt, True)
    df.to_csv(f'{OUTD}/{name}.results', sep='\t', index=False)
    with open(f'{OUTD}/{name}.log', 'w') as L:
        L.write(f'S-LDSC inmem model {name} (exact LDSC Hsq math)\n')
        L.write(f'ref: {ref_prefixes} weights: {w_kind} allM: {allM}\n')
        L.write(f'reg SNPs: {n_snp} (removed chisq>{chisq_max}: {removed}) n_annot: {n_annot} n_blocks: {n_blocks}\n')
        L.write(f'M_tot (annot): {Mt}\n')
        L.write(f'Total Observed scale h2: {float(hsqhat.tot):.4f} ({float(hsqhat.tot_se):.4f})\n')
        L.write(f'Intercept: {float(hsqhat.intercept):.4f} ({float(hsqhat.intercept_se):.4f})\n')
        L.write(f'Mean Chi^2: {float(np.mean(chisq)):.4f}\n')
        L.write(str(df) + '\n')
        L.write(f'elapsed {time.time()-t0:.1f}s\n')
    log(f'{name}: n={n_snp} h2={float(hsqhat.tot):.4f}({float(hsqhat.tot_se):.4f}) '
        f'int={float(hsqhat.intercept):.4f} t={time.time()-t0:.1f}s')
    del X, Xw, Zw, Nw, chisq, hsqhat, df, O

for m, spec in MODELS.items():
    run_model(m, *spec)

# ---- 7) verify vs CLI ----
log('verifying vs CLI (pass: relerr<1e-7 OR absdiff<1e-7; latter only for ~0 clipped SEs)...')
for name, cli in [('B_evo2', '/tmp/B_evo2_cli.results'),
                  ('C_baseline', '/tmp/C_baseline_cli.results')]:
    d1 = pd.read_csv(f'{OUTD}/{name}.results', sep='\t')
    d2 = pd.read_csv(cli, sep='\t')
    assert list(d1['Category']) == list(d2['Category'])
    num = ['Prop._SNPs', 'Prop._h2', 'Prop._h2_std_error', 'Enrichment',
           'Enrichment_std_error', 'Coefficient', 'Coefficient_std_error',
           'Coefficient_z-score']
    for c in num:
        a = d1[c].values; b = d2[c].values
        ad = np.abs(a - b)
        r = ad / np.maximum(1e-12, np.abs(b))
        ok = (r < 1e-7) | (ad < 1e-7)
        log(f'{name} {c} maxrelerr {float(r.max()):.2e} maxabsdiff {float(ad.max()):.2e} pass={bool(ok.all())}')
        assert bool(ok.all()), (name, c, float(r.max()), float(ad.max()))
    for ext in ['cov', 'delete', 'part_delete']:
        a = np.loadtxt(f'{OUTD}/{name}.{ext}')
        b = np.loadtxt(cli.replace('.results', f'.{ext}'))
        ad = np.abs(a - b)
        r = ad / np.maximum(1e-12, np.abs(b))
        ok = (r < 1e-7) | (ad < 1e-7)
        log(f'{name} {ext} maxrelerr {float(r.max()):.2e} maxabsdiff {float(ad.max()):.2e} pass={bool(ok.all())}')
        assert bool(ok.all()), (name, ext, float(r.max()), float(ad.max()))
log('VERIFY OK (<1e-7 estimates AND jackknife SEs)')

# ---- 8) exact CLI commands ----
REFD = 'results/sldsc_full_ref'
FRQF = 'files/frq/1000G_Phase3_frq/1000G.EUR.QC.'
with open('logs/sldsc_full_commands.txt', 'w') as f:
    for m, (refs, wk, allM) in MODELS.items():
        ref = ','.join(f'{REFD}/{p}.' for p in refs)
        w = f'{LDF}/weights_full.' if wk == 'full' else \
            'files/weights_hm3/1000G_Phase3_weights_hm3_no_MHC/weights.hm3_noMHC.'
        cmd = (f'OPENBLAS_NUM_THREADS=4 .venv/bin/python scripts/ldsc/ldsc.py --h2 {SS} '
               f'--ref-ld-chr {ref} --w-ld-chr {w} --overlap-annot '
               f'--frqfile-chr {FRQF} --print-coefficients --print-cov --print-delete-vals'
               + (' --not-M-5-50' if allM else '') + f' --out results/sldsc_full/{m} # {m}\n')
        f.write(cmd)
log('wrote logs/sldsc_full_commands.txt')
log(f'TOTAL {time.time()-T0:.1f}s DONE')
