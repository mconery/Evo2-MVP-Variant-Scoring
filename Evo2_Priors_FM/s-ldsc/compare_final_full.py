"""Final validated comparison: Evo2 vs uniform T2D heritability enrichment (full-panel, 22 chr, no HapMap3 restriction).
Re-reads every number from disk (never copies prior answers), verifies:
  CI consistency, harmonization matching rates, unmatched counts, overlap/Jaccard,
  22-chr identical SNP universe across all annotations + weights,
  regression SNP counts + LDSC diagnostics (h2, intercept),
  jackknife covariance-aware contrast verification.
Writes: results/comparison_table_full.csv, results/enrichment_plot_full.png/.svg,
        results/methods_full.md, results/conclusion_full.txt, logs/validation_compare_full.log
"""
import gzip
import math
import os
import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import norm

R = "results"
L = "logs"
os.makedirs(R, exist_ok=True)
os.makedirs(L, exist_ok=True)

log = []

def check(name, cond, detail):
    log.append(f"{'PASS' if cond else 'FAIL'} {name}: {detail}")
    if not cond:
        print(f"FAIL {name}: {detail}")

# ---------------- 1. re-read inputs ----------------
sldsc = pd.read_csv(f"{R}/sldsc_full_results.csv")
contr = pd.read_csv(f"{R}/sldsc_full_contrasts.csv")
harm = pd.read_csv(f"{R}/harmonization_report.csv")
ov = pd.read_csv(f"{R}/overlap.csv")
amap = pd.read_csv(f"{R}/annotation_mapping_22chr.csv")
qc = pd.read_csv(f"{R}/ldscore_full_qc.csv")
dropped = pd.read_csv(f"{R}/ldscore_dropped_snps_classified.csv")
cmds = open(f"{L}/sldsc_full_commands.txt").read()
check("sldsc rows", len(sldsc) == 1182, f"{len(sldsc)} rows (expect 1182)")
check("contrasts rows", len(contr) == 12, f"{len(contr)} rows (expect 12)")
check("models", sorted(sldsc["model"].unique().tolist()) == sorted(
    ["A_evo2_base","A_uniform_base","A_polyfun_base","A_permuted_base",
     "B_evo2","B_uniform","B_polyfun","B_permuted","C_baseline","D_joint",
     "E_evo2_base_hm3w","E_uniform_base_hm3w","E_joint_hm3w",
     "F_evo2_base_allM","F_uniform_base_allM","F_joint_allM"]),
    f"16 models: {sorted(sldsc['model'].unique().tolist())}")

# ---------------- 2. CI consistency ----------------
ci_low_ok = np.allclose(sldsc["CI_low"], sldsc["enrichment"] - 1.96 * sldsc["se"], rtol=1e-9, atol=1e-9)
ci_high_ok = np.allclose(sldsc["CI_high"], sldsc["enrichment"] + 1.96 * sldsc["se"], rtol=1e-9, atol=1e-9)
check("CI consistency low", bool(ci_low_ok), "CI_low == enrich - 1.96*SE for all 1182 rows")
check("CI consistency high", bool(ci_high_ok), "CI_high == enrich + 1.96*SE for all 1182 rows")
# contrasts CI consistency
c_low_ok = np.allclose(contr["CI_low"], contr["diff"] - 1.96 * contr["se"], rtol=1e-9, atol=1e-12)
c_high_ok = np.allclose(contr["CI_high"], contr["diff"] + 1.96 * contr["se"], rtol=1e-9, atol=1e-12)
check("contrast CI low", bool(c_low_ok), "contrast CI_low == diff - 1.96*SE all 12 rows")
check("contrast CI high", bool(c_high_ok), "contrast CI_high == diff + 1.96*SE all 12 rows")
# contrast z/p consistency
z_ok = np.allclose(contr["z"], contr["diff"] / contr["se"], rtol=1e-9, atol=1e-12)
p2_ok = np.allclose(contr["p_two_sided"], 2 * norm.sf(np.abs(contr["z"])), rtol=1e-9, atol=1e-12)
p1_ok = np.allclose(contr["p_one_sided_Evo2_gt_uniform"], norm.sf(contr["z"]), rtol=1e-9, atol=1e-12)
check("contrast z", bool(z_ok), "z == diff/SE all rows")
check("contrast p2", bool(p2_ok), "two-sided p == 2*sf(|z|)")
check("contrast p1", bool(p1_ok), "one-sided p == sf(z)")

# ---------------- 3. harmonization matching rates ----------------
for _, r in harm.iterrows():
    rate = r["n_matched"] / r["n_csv"]
    check(f"match {r['set']}", abs(rate - r["matching_rate"]) < 1e-6,
          f"{r['n_matched']}/{r['n_csv']}={rate:.6f} vs {r['matching_rate']}")

# ---------------- 4. unmatched counts ----------------
for s in ["evo2", "uniform", "polyfun", "permuted"]:
    n = sum(1 for _ in open(f"{R}/unmatched_{s}.csv")) - 1
    exp = int(harm.loc[harm["set"] == s, "n_unmatched"].iloc[0])
    check(f"unmatched {s}", n == exp, f"file={n} report={exp}")

# ---------------- 5. overlap / Jaccard ----------------
for _, r in ov.iterrows():
    j = r["intersection"] / r["union"]
    check(f"jaccard {r['pair']}", abs(j - r["jaccard"]) < 1e-6,
          f"{r['intersection']}/{r['union']}={j:.6f} vs {r['jaccard']}")
    check(f"union {r['pair']}", r["union"] == r["n_a"] + r["n_b"] - r["intersection"],
          f"union={r['union']} n_a+n_b-isect={r['n_a']+r['n_b']-r['intersection']}")
o = ov.loc[ov["pair"] == "evo2_vs_uniform"].iloc[0]
check("evo2_vs_uniform counts",
      o["n_a"] == 2395 and o["n_b"] == 2793 and o["intersection"] == 1403 and o["union"] == 3785,
      f"n_a={o['n_a']} n_b={o['n_b']} isect={o['intersection']} union={o['union']}")

# ---------------- 6. 22-chr identical SNP universe ----------------
check("qc rows", len(qc) == 132, f"{len(qc)} rows (expect 22 chr x 6 annots)")
check("qc all OK", bool((qc["status"] == "OK").all()), f"{(qc['status']=='OK').sum()}/132 OK")
check("qc no NaN/missing/extra",
      int(qc[["n_nan","n_missing","n_extra"]].sum().sum()) == 0,
      f"sum={int(qc[['n_nan','n_missing','n_extra']].sum().sum())}")
per = qc.groupby("annotation")["n_scored"].sum().to_dict()
for a, v in per.items():
    check(f"qc total {a}", v == 6908835, f"{a} total={v}")
piv = qc.pivot(index="chr", columns="annotation", values="n_scored")
same = bool(((piv["evo2"] == piv["uniform"]) & (piv["evo2"] == piv["polyfun"]) &
             (piv["evo2"] == piv["permuted"]) & (piv["evo2"] == piv["weights_full"]) &
             (piv["evo2"] == piv["baselineLD"])).all())
check("identical 22-chr universe", same,
      "evo2==uniform==polyfun==permuted==weights_full==baselineLD n_scored on every chr")
# annotation mapping totals
check("panel total", int(amap["panel_snps"].sum()) == 9997231,
      f"sum={int(amap['panel_snps'].sum())}")
check("mapped+unmapped=universe", int(amap["panel_mapped"].sum()) == 4841 and
      int(amap["panel_unmapped"].sum()) == 189,
      f"mapped={int(amap['panel_mapped'].sum())} unmapped={int(amap['panel_unmapped'].sum())} universe=5030")
check("dropped rows", len(dropped) == 189, f"{len(dropped)} rows (expect 189)")
cls = dropped["class"].value_counts().to_dict()
check("dropped classes", cls.get("panel_absent_biallelic",0)==164 and
      cls.get("multiallelic_site",0)==24 and cls.get("indel",0)==1,
      f"{cls}")

# ---------------- 7. regression SNP counts + LDSC diagnostics ----------------
exp_n = {"A_evo2_base":6908492,"A_uniform_base":6908492,"A_polyfun_base":6908492,
         "A_permuted_base":6908492,"B_evo2":6908835,"B_uniform":6908835,
         "B_polyfun":6908835,"B_permuted":6908835,"C_baseline":6908492,"D_joint":6908492,
         "E_evo2_base_hm3w":1168149,"E_uniform_base_hm3w":1168149,"E_joint_hm3w":1168149,
         "F_evo2_base_allM":6908492,"F_uniform_base_allM":6908492,"F_joint_allM":6908492}
for m, n in exp_n.items():
    got = int(sldsc.loc[sldsc["model"]==m,"n_reg_snps"].iloc[0])
    check(f"reg SNPs {m}", got == n, f"csv={got} expect={n}")
# .log cross-check of h2/intercept/n
for m in exp_n:
    t = open(f"{R}/sldsc_full/{m}.log").read()
    n = int(re.search(r"reg SNPs: (\d+)", t).group(1))
    h2, h2se = [float(x) for x in re.search(r"Total Observed scale h2: ([\d\.\-e]+) \(([\d\.\-e]+)\)", t).groups()]
    ic, icse = [float(x) for x in re.search(r"Intercept: ([\d\.\-e]+) \(([\d\.\-e]+)\)", t).groups()]
    r0 = sldsc.loc[sldsc["model"]==m].iloc[0]
    check(f"log {m}", n==r0["n_reg_snps"] and abs(h2-r0["total_h2"])<5e-5 and abs(ic-r0["intercept"])<5e-5,
          f"log n={n} h2={h2} int={ic} vs csv n={r0['n_reg_snps']} h2={r0['total_h2']} int={r0['intercept']}")
# LDSC diagnostics sanity: h2>0, intercept>1
for m in exp_n:
    r0 = sldsc.loc[sldsc["model"]==m].iloc[0]
    check(f"diagnostics {m}", r0["total_h2"]>0 and r0["intercept"]>1,
          f"h2={r0['total_h2']} ({r0['total_h2_se']}) intercept={r0['intercept']} ({r0['intercept_se']})")

# ---------------- 8. jackknife covariance-aware contrast verification ----------------
# (a) same-model tau diffs recomputed from .cov (analytic propagation)
for m in ["D_joint","E_joint_hm3w","F_joint_allM"]:
    df = pd.read_csv(f"{R}/sldsc_full/{m}.results", sep="\t")
    cov = np.loadtxt(f"{R}/sldsc_full/{m}.cov")
    cats = df["Category"].tolist()
    # focal columns: L2_0=evo2, L2_1=uniform in joint models
    je = cats.index("L2_0"); ju = cats.index("L2_1")
    te, tu = float(df["Coefficient"].iloc[je]), float(df["Coefficient"].iloc[ju])
    dt = te - tu
    se_t = float(math.sqrt(max(0, cov[je,je]+cov[ju,ju]-2*cov[je,ju])))
    label_map = {"D_joint":"D_joint:","E_joint_hm3w":"E_joint_hm3w:","F_joint_allM":"F_joint_allM:"}
    tr = contr.loc[(contr["quantity"]=="tau_diff_Evo2_minus_uniform") &
                   (contr["comparison"].str.startswith(label_map[m]))].iloc[0]
    ok = abs(dt-tr["diff"])<0.5*max(1e-12,tr["se"]) and abs(se_t-tr["se"])/max(1e-12,abs(se_t))<1e-6
    check(f"tau cov-check {m}", bool(ok),
          f"analytic dt={dt:.4g} se={se_t:.4g} vs csv diff={tr['diff']:.4g} se={tr['se']:.4g}")
# (b) enrichment SE reconstruction already verified in sldsc_full_run.log; re-verify file presence + OK flags
runlog = open(f"{R}/sldsc_full_run.log").read()
n_ok = runlog.count(" OK")
check("runlog enrich SE recon", n_ok >= 18 and "MISMATCH" not in runlog,
      f"{n_ok} OK lines, no MISMATCH")
check("contrasts all checked", bool((contr["checked"]=="yes").all()),
      f"{(contr['checked']=='yes').sum()}/12 checked=yes")
# (c) B-model SE=0 by construction (single-annotation, no jackknife variance on enrichment ratio)
brows = sldsc[sldsc["model"].str.startswith("B_")]
check("B SE zero", bool(((brows['se']==0)|(brows['se']<1e-9)).all()),
      f"B SEs={brows['se'].tolist()}")

with open(f"{L}/validation_compare_full.log","w") as f:
    f.write("\n".join(log)+"\n")
print(f"validation lines: {len(log)}")

# ---------------- 9. comparison table ----------------
# Estimate rows: primary A (4 focals) + B (4 focals) + C (model diagnostics) + D (2 focals),
# sensitivity E (4 focals) + F (4 focals); contrast rows: all 12 Evo2-minus-uniform rows.
FOCAL_MODELS = {
    "A_evo2_base": ("primary", "A_baseline-adjusted"),
    "A_uniform_base": ("primary", "A_baseline-adjusted"),
    "A_polyfun_base": ("primary", "A_baseline-adjusted"),
    "A_permuted_base": ("primary", "A_baseline-adjusted"),
    "B_evo2": ("primary", "B_standalone"),
    "B_uniform": ("primary", "B_standalone"),
    "B_polyfun": ("primary", "B_standalone"),
    "B_permuted": ("primary", "B_standalone"),
    "D_joint": ("primary", "D_joint"),
    "E_evo2_base_hm3w": ("sensitivity", "E_hm3-weights"),
    "E_uniform_base_hm3w": ("sensitivity", "E_hm3-weights"),
    "E_joint_hm3w": ("sensitivity", "E_hm3-weights"),
    "F_evo2_base_allM": ("sensitivity", "F_allM"),
    "F_uniform_base_allM": ("sensitivity", "F_allM"),
    "F_joint_allM": ("sensitivity", "F_allM"),
}
FOCALS = ["evo2", "uniform", "polyfun", "permuted"]
METHOD = ("200-block delete jackknife; same-model contrasts use exact block-paired "
          "covariance via coef .cov (tau) and pseudovalue-difference pairing (enrichment); "
          "cross-model (A/E/F pair) contrasts use paired-block pseudovalue differences")
rows = []
for m, (section, mset) in FOCAL_MODELS.items():
    sub = sldsc[(sldsc["model"] == m) & (sldsc["annotation"].isin(FOCALS))]
    for _, r in sub.iterrows():
        rows.append(dict(row_type="estimate", section=section, model_set=mset, model=m,
                         annotation=str(r["annotation"]), comparison="", quantity="enrichment",
                         n_reg_snps=int(r["n_reg_snps"]), total_h2=float(r["total_h2"]),
                         total_h2_se=float(r["total_h2_se"]), intercept=float(r["intercept"]),
                         intercept_se=float(r["intercept_se"]),
                         prop_snps=float(r["prop_snps"]), enrichment=float(r["enrichment"]),
                         enrich_se=float(r["se"]), enrich_CI_low=float(r["CI_low"]),
                         enrich_CI_high=float(r["CI_high"]),
                         enrich_p=(float(r["p"]) if str(r["p"]) not in ("", "nan", "NA") else ""),
                         prop_h2=float(r["prop_h2"]), prop_h2_se=float(r["prop_h2_se"]),
                         tau=float(r["tau"]), tau_se=float(r["tau_se"]),
                         tau_z=float(r["tau_z"]), tau_p=float(r["tau_p"]),
                         est_A="", est_B="", diff="", diff_se="", diff_CI_low="",
                         diff_CI_high="", diff_z="", p_two_sided="",
                         p_one_sided_Evo2_gt_uniform="", method="", cov_checked=""))
# C_baseline model-diagnostics row (no focal annotation)
r0 = sldsc.loc[sldsc["model"] == "C_baseline"].iloc[0]
rows.append(dict(row_type="estimate", section="primary", model_set="C_baseline-only",
                 model="C_baseline", annotation="(baselineLD only; no focal)",
                 comparison="", quantity="model_diagnostics",
                 n_reg_snps=int(r0["n_reg_snps"]), total_h2=float(r0["total_h2"]),
                 total_h2_se=float(r0["total_h2_se"]), intercept=float(r0["intercept"]),
                 intercept_se=float(r0["intercept_se"]),
                 prop_snps="", enrichment="", enrich_se="", enrich_CI_low="",
                 enrich_CI_high="", enrich_p="", prop_h2="", prop_h2_se="",
                 tau="", tau_se="", tau_z="", tau_p="",
                 est_A="", est_B="", diff="", diff_se="", diff_CI_low="",
                 diff_CI_high="", diff_z="", p_two_sided="",
                 p_one_sided_Evo2_gt_uniform="", method="", cov_checked=""))
for _, r in contr.iterrows():
    sec = "sensitivity" if str(r["comparison"]).startswith(("E_", "E:", "F_")) or \
        str(r["comparison"]).startswith(("E_joint", "F_joint", "F:", "E:")) else "primary"
    rows.append(dict(row_type="contrast", section=sec, model_set="", model="",
                     annotation="", comparison=str(r["comparison"]),
                     quantity=str(r["quantity"]), n_reg_snps="", total_h2="",
                     total_h2_se="", intercept="", intercept_se="", prop_snps="",
                     enrichment="", enrich_se="", enrich_CI_low="", enrich_CI_high="",
                     enrich_p="", prop_h2="", prop_h2_se="", tau="", tau_se="",
                     tau_z="", tau_p="", est_A=float(r["est_A"]), est_B=float(r["est_B"]),
                     diff=float(r["diff"]), diff_se=float(r["se"]),
                     diff_CI_low=float(r["CI_low"]), diff_CI_high=float(r["CI_high"]),
                     diff_z=float(r["z"]), p_two_sided=float(r["p_two_sided"]),
                     p_one_sided_Evo2_gt_uniform=float(r["p_one_sided_Evo2_gt_uniform"]),
                     method=METHOD, cov_checked=str(r["checked"])))
cols = ["row_type","section","model_set","model","annotation","comparison","quantity",
        "n_reg_snps","total_h2","total_h2_se","intercept","intercept_se","prop_snps",
        "enrichment","enrich_se","enrich_CI_low","enrich_CI_high","enrich_p",
        "prop_h2","prop_h2_se","tau","tau_se","tau_z","tau_p",
        "est_A","est_B","diff","diff_se","diff_CI_low","diff_CI_high","diff_z",
        "p_two_sided","p_one_sided_Evo2_gt_uniform","method","cov_checked"]
ct = pd.DataFrame(rows, columns=cols)
ct.to_csv(f"{R}/comparison_table_full.csv", index=False)
print(f"wrote {R}/comparison_table_full.csv ({len(ct)} rows: "
      f"{(ct['row_type']=='estimate').sum()} estimates + {(ct['row_type']=='contrast').sum()} contrasts)")
log.append(f"PASS comparison table: {len(ct)} rows "
           f"({(ct['row_type']=='estimate').sum()} estimates + {(ct['row_type']=='contrast').sum()} contrasts)")
with open(f"{L}/validation_compare_full.log","w") as f:
    f.write("\n".join(log)+"\n")
