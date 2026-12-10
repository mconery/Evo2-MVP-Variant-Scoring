#!/usr/bin/env python
"""
Step 5b: Build PolyFun-informed CARMA prior files for all T2D EUR loci, using
PolyFun's precomputed genome-wide per-SNP heritabilities.

Source: the two files shipped in the PolyFun GitHub repo
  snpvar_meta.chr1_7.parquet, snpvar_meta.chr8_22.parquet
(UK Biobank imputed SNPs, hg19; columns include CHR, BP, A1, A2 and
`snpvar_bin`, the per-SNP heritability PolyFun uses as its prior). These are
functional priors meta-analysed across UK Biobank traits, not T2D-specific.

Conversion to CARMA format (same layout as the Evo2 prior files):
  SNP_ID        MVP variant ID, exactly as in {locus}.variants.tsv
  prior_weight  snpvar / median(snpvar of matched variants in the locus).
                A typical variant gets 1.0, which is also the neutral weight
                finemap_CARMA_t2d.R gives to unmatched variants. Unmatched
                variants are written as NA (the R script fills 1.0).
  snpvar, polyfun_snp, match_method   provenance columns

Before scaling, snpvar is floored the same way PolyFun's extract_snpvar.py does
it: values below (genome-wide max snpvar) / q are raised to that floor, which
caps the largest:smallest prior ratio at q (default 100, as in PolyFun; --q 0
turns this off). PolyFun's prior causal probability is proportional to snpvar
within a locus, and a per-locus rescaling preserves those ratios.

Matching MVP variants to PolyFun rows (--match-on):
  position  chr + pos + unordered alleles, strand flips allowed (default).
            MVP variant files and the PolyFun files are both hg19.
  rsid      rsID, with an allele check when alleles are known on both sides.
            Only available if the parquet files carry a SNP column of rsIDs.

Rerun safety:
  - Loci that already have a prior file (or a .nomatch marker) are skipped.
  - The parquet files are read only if at least one locus still needs work,
    in batches, keeping only rows we can use.
  - Files are written to a temp name and renamed, so a killed job never leaves
    a half-written prior file.
  - If the overall match rate across pending loci is below --min-match-rate,
    nothing is written and per-locus rates go to
    polyfun_match_summary.ABORTED.tsv.

Requires pandas and pyarrow.

Output:
  {BASE}/priors_polyfun/{locus_id}.polyfun_prior_weights.tsv
  {BASE}/priors_polyfun/{locus_id}.polyfun_prior_weights.nomatch  (0 matches)
  {BASE}/priors_polyfun/polyfun_match_summary.tsv  (appended per run)
"""

import argparse
import os
import re
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

BASE = "/grand/GeomicVar/mconery/evo2_variant_scoring_mapping"
DEFAULT_LOCI_FILE = Path(BASE) / "loci_definition" / "t2d_eur_loci.tsv"
DEFAULT_SUMSTATS_DIR = Path(BASE) / "variant_lists"
DEFAULT_OUT_DIR = Path(BASE) / "priors_polyfun"
DEFAULT_SNPVAR_DIR = "/grand/GeomicVar/mconery/resources/polyfun/polyfun_repo"
SNPVAR_FILES = ["snpvar_meta.chr1_7.parquet", "snpvar_meta.chr8_22.parquet"]

PRIOR_SUFFIX = ".polyfun_prior_weights.tsv"
NOMATCH_SUFFIX = ".polyfun_prior_weights.nomatch"

# MVP variant file layout: SNP_ID (rsID), CHR, POS, REF, ALT, ...
RSID_RE = re.compile(r"^rs\d+$")
_COMP = str.maketrans("ACGTacgt", "TGCAtgca")


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def norm_chr(s: pd.Series) -> pd.Series:
    s = s.astype(str).str.strip().str.replace(r"^chr", "", regex=True, flags=re.IGNORECASE).str.upper()
    return s.replace({"23": "X", "M": "MT"})


def allele_key(a1: pd.Series, a2: pd.Series) -> np.ndarray:
    """Unordered allele pair, e.g. ('G','A') -> 'A|G'."""
    a1 = pd.Series(a1).astype(str).str.upper().to_numpy()
    a2 = pd.Series(a2).astype(str).str.upper().to_numpy()
    return np.where(a1 <= a2, np.char.add(np.char.add(a1.astype(str), "|"), a2.astype(str)),
                    np.char.add(np.char.add(a2.astype(str), "|"), a1.astype(str)))


def complement_key(key) -> np.ndarray:
    parts = pd.Series(key).str.split("|", expand=True)
    return allele_key(parts[0].str.translate(_COMP), parts[1].str.translate(_COMP))


def atomic_write_text(path: Path, writer) -> None:
    fd, tmp = tempfile.mkstemp(dir=path.parent, prefix=f".{path.name}.", suffix=".tmp")
    os.close(fd)
    try:
        writer(tmp)
        os.replace(tmp, path)
    finally:
        if os.path.exists(tmp):
            os.remove(tmp)


def pick(cols, *candidates):
    lower = {c.lower(): c for c in cols}
    for c in candidates:
        if c.lower() in lower:
            return lower[c.lower()]
    return None


# ---------------------------------------------------------------------------
# MVP variant files
# ---------------------------------------------------------------------------

def parse_variants(path: Path) -> pd.DataFrame:
    """SNP_ID, rsid, chr, pos, akey from an MVP {locus}.variants.tsv."""
    ss = pd.read_csv(path, sep="\t", dtype=str)
    if "SNP_ID" not in ss.columns:
        raise ValueError(f"{path}: no SNP_ID column")
    chr_col = pick(ss.columns, "CHR", "CHROM", "chromosome") or ss.columns[1]
    pos_col = pick(ss.columns, "POS", "BP", "position") or ss.columns[2]
    ref_col = pick(ss.columns, "REF") or ss.columns[3]
    alt_col = pick(ss.columns, "ALT") or ss.columns[4]
    out = pd.DataFrame({
        "SNP_ID": ss["SNP_ID"],
        "rsid": ss["SNP_ID"].where(ss["SNP_ID"].str.match(RSID_RE)),
        "chr": norm_chr(ss[chr_col]),
        "pos": pd.to_numeric(ss[pos_col], errors="coerce"),
        "akey": allele_key(ss[ref_col], ss[alt_col]),
    })
    if out["pos"].isna().mean() > 0.5:
        raise ValueError(f"{path}: column '{pos_col}' does not look like positions")
    return out


# ---------------------------------------------------------------------------
# PolyFun snpvar parquet files
# ---------------------------------------------------------------------------

def iter_parquet_batches(path: str, batch_size: int = 1_000_000):
    """Yield pandas DataFrames with standardised columns CHR, BP, A1, A2, snpvar[, SNP]."""
    try:
        import pyarrow.parquet as pq
    except ImportError:
        sys.exit("ERROR: reading the PolyFun parquet files needs pyarrow (pip install pyarrow).")
    pf = pq.ParquetFile(path)
    names = pf.schema_arrow.names
    colmap = {
        "CHR": pick(names, "CHR", "CHROM"),
        "BP": pick(names, "BP", "POS"),
        "A1": pick(names, "A1"),
        "A2": pick(names, "A2"),
        "snpvar": pick(names, "snpvar_bin", "SNPVAR", "snpvar"),
        "SNP": pick(names, "SNP", "rsid"),
    }
    missing = [k for k, v in colmap.items() if v is None and k != "SNP"]
    if missing:
        sys.exit(f"ERROR: {path} lacks columns {missing}. Columns present: {names}")
    use = {k: v for k, v in colmap.items() if v is not None}
    for batch in pf.iter_batches(batch_size=batch_size, columns=list(use.values())):
        df = batch.to_pandas()
        yield df.rename(columns={v: k for k, v in use.items()})


def load_snpvar(files, how, keys, batch_reader=iter_parquet_batches):
    """
    Stream the PolyFun files, keep rows whose key is in `keys`, and track the
    genome-wide maximum snpvar (needed for PolyFun's q floor).
    """
    kept, n_read, gmax = [], 0, 0.0
    for f in files:
        for b in batch_reader(f):
            n_read += len(b)
            gmax = max(gmax, float(np.nanmax(b["snpvar"].to_numpy(dtype=float))) if len(b) else 0.0)
            if how == "rsid":
                if "SNP" not in b:
                    sys.exit("ERROR: --match-on rsid but the PolyFun files have no SNP column; "
                             "use --match-on position.")
                mask = b["SNP"].isin(keys)
            else:
                key = norm_chr(b["CHR"]) + ":" + b["BP"].astype(np.int64).astype(str)
                mask = key.isin(keys)
            if mask.any():
                kept.append(b.loc[mask.to_numpy()])
            print(f"  ... scanned {n_read:,} PolyFun rows", file=sys.stderr, end="\r")
    print("", file=sys.stderr)
    cols = ["CHR", "BP", "A1", "A2", "snpvar", "SNP"]
    pf = pd.concat(kept, ignore_index=True) if kept else pd.DataFrame(columns=cols)
    if "SNP" not in pf:
        pf["SNP"] = pd.NA
    pf["chr"] = norm_chr(pf["CHR"])
    pf["pos"] = pf["BP"].astype(float)
    pf["akey"] = allele_key(pf["A1"], pf["A2"]) if len(pf) else pd.Series(dtype=str)
    pf["akey_comp"] = complement_key(pf["akey"]) if len(pf) else pd.Series(dtype=str)
    print(f"Kept {len(pf):,} of {n_read:,} PolyFun rows relevant to pending loci "
          f"(genome-wide max snpvar = {gmax:.4g})", file=sys.stderr)
    return pf, gmax


def match_locus(v: pd.DataFrame, pf: pd.DataFrame, how: str) -> pd.DataFrame:
    """Add snpvar / polyfun_snp / match_method to v (unordered alleles, strand flips allowed)."""
    vv = v.reset_index()
    if how == "rsid":
        m = vv.dropna(subset=["rsid"]).merge(pf, left_on="rsid", right_on="SNP", suffixes=("", "_pf"))
    else:
        m = vv.dropna(subset=["chr", "pos"]).merge(pf, on=["chr", "pos"], suffixes=("", "_pf"))
    if len(m):
        m = m[(m["akey"] == m["akey_pf"]) | (m["akey"] == m["akey_comp"])]
        m = m.drop_duplicates(subset=["index"], keep="first").set_index("index")

    out = v.copy()
    out["snpvar"] = np.nan
    out["polyfun_snp"] = pd.NA
    out["match_method"] = pd.NA
    if len(m):
        out.loc[m.index, "snpvar"] = m["snpvar"].astype(float)
        snp_label = m["SNP"].where(m["SNP"].notna(),
                                   m["chr"] + ":" + m["pos"].astype(np.int64).astype(str)
                                   + ":" + m["A1"].astype(str) + ":" + m["A2"].astype(str))
        out.loc[m.index, "polyfun_snp"] = snp_label
        out.loc[m.index, "match_method"] = how
    return out


def to_prior_table(matched: pd.DataFrame, floor: float) -> pd.DataFrame:
    snpvar = matched["snpvar"].astype(float)
    if floor > 0:
        snpvar = snpvar.where(snpvar.isna() | (snpvar >= floor), floor)
    ok = snpvar[snpvar > 0]
    weight = snpvar / ok.median() if len(ok) else snpvar * np.nan
    return pd.DataFrame({
        "SNP_ID": matched["SNP_ID"],
        "prior_weight": weight,
        "snpvar": snpvar,
        "polyfun_snp": matched["polyfun_snp"],
        "match_method": matched["match_method"],
    })


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main(batch_reader=iter_parquet_batches):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--snpvar-dir", default=DEFAULT_SNPVAR_DIR,
                    help="Folder holding snpvar_meta.chr1_7.parquet and snpvar_meta.chr8_22.parquet")
    ap.add_argument("--loci-file", default=str(DEFAULT_LOCI_FILE))
    ap.add_argument("--sumstats-dir", default=str(DEFAULT_SUMSTATS_DIR))
    ap.add_argument("--out-dir", default=str(DEFAULT_OUT_DIR))
    ap.add_argument("--match-on", choices=["position", "rsid"], default="position")
    ap.add_argument("--q", type=float, default=100,
                    help="Cap on the largest:smallest snpvar ratio, as in PolyFun (0 = no cap)")
    ap.add_argument("--min-match-rate", type=float, default=0.5,
                    help="Abort without writing if the overall fraction of matched variants is below this")
    ap.add_argument("--force", action="store_true", help="Rebuild prior files that already exist")
    args = ap.parse_args()

    files = [str(Path(args.snpvar_dir) / f) for f in SNPVAR_FILES]
    missing = [f for f in files if not Path(f).exists()]
    if missing:
        sys.exit(f"ERROR: PolyFun snpvar files not found: {missing}. If they are tiny text files, "
                 f"run `git lfs pull` in the repo.")

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    sumstats_dir = Path(args.sumstats_dir)
    loci = pd.read_csv(args.loci_file, sep="\t", dtype={"chr": str})

    # 1) Which loci still need a prior file?
    pending, n_done, n_missing = {}, 0, 0
    for locus_id in loci["locus_id"]:
        if not args.force and ((out_dir / f"{locus_id}{PRIOR_SUFFIX}").exists()
                               or (out_dir / f"{locus_id}{NOMATCH_SUFFIX}").exists()):
            n_done += 1
            continue
        vfile = sumstats_dir / f"{locus_id}.variants.tsv"
        if not vfile.exists():
            print(f"SKIP (no sumstats): {locus_id}", file=sys.stderr)
            n_missing += 1
            continue
        pending[locus_id] = parse_variants(vfile)

    print(f"{n_done} loci already have PolyFun priors; {len(pending)} to build; "
          f"{n_missing} without sumstats", file=sys.stderr)
    if not pending:
        return

    # 2) Stream PolyFun once, filtered to the keys we need
    if args.match_on == "rsid":
        keys = set().union(*(set(v["rsid"].dropna()) for v in pending.values()))
    else:
        keys = set()
        for v in pending.values():
            ok = v.dropna(subset=["chr", "pos"])
            keys |= set(ok["chr"] + ":" + ok["pos"].astype(np.int64).astype(str))
    print(f"Matching on: {args.match_on}", file=sys.stderr)
    pf, gmax = load_snpvar(files, args.match_on, keys, batch_reader)
    floor = gmax / args.q if args.q and args.q > 0 else 0.0

    # 3) Match every pending locus, then sanity-check before writing anything
    results, summary = {}, []
    for locus_id, v in pending.items():
        m = match_locus(v, pf, args.match_on)
        n, k = len(m), int(m["snpvar"].notna().sum())
        results[locus_id] = m
        summary.append({"locus_id": locus_id, "n_variants": n, "n_matched": k,
                        "match_rate": k / n if n else 0.0, "match_method": args.match_on,
                        "source": "snpvar_meta", "q": args.q})
        if n and k / n < 0.5:
            print(f"NOTE: low PolyFun match rate for {locus_id}: {k}/{n}", file=sys.stderr)

    summ = pd.DataFrame(summary)
    overall = summ["n_matched"].sum() / max(summ["n_variants"].sum(), 1)
    print(f"Overall PolyFun match rate: {summ['n_matched'].sum():,}/{summ['n_variants'].sum():,} "
          f"({overall:.1%})", file=sys.stderr)
    if overall < args.min_match_rate:
        diag = out_dir / "polyfun_match_summary.ABORTED.tsv"
        summ.to_csv(diag, sep="\t", index=False)
        sys.exit(f"ERROR: overall match rate {overall:.1%} is below --min-match-rate "
                 f"{args.min_match_rate:.0%}. Nothing written. Per-locus rates: {diag}")

    # 4) Write
    n_written = n_nomatch = 0
    for locus_id, m in results.items():
        if m["snpvar"].notna().sum() == 0:
            atomic_write_text(out_dir / f"{locus_id}{NOMATCH_SUFFIX}",
                              lambda p: Path(p).write_text("No variants matched the PolyFun snpvar files.\n"))
            n_nomatch += 1
            continue
        table = to_prior_table(m, floor)
        atomic_write_text(out_dir / f"{locus_id}{PRIOR_SUFFIX}",
                          lambda p, t=table: t.to_csv(p, sep="\t", index=False, na_rep="NA"))
        n_written += 1

    summ_file = out_dir / "polyfun_match_summary.tsv"
    summ.to_csv(summ_file, sep="\t", index=False, mode="a", header=not summ_file.exists())
    print(f"Wrote {n_written} PolyFun prior files to {out_dir} ({n_nomatch} loci had no matches)",
          file=sys.stderr)


if __name__ == "__main__":
    main()
