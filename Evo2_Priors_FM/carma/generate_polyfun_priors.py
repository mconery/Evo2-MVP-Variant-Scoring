#!/usr/bin/env python
"""
Step 5b: Build PolyFun-informed CARMA prior files for all T2D EUR loci.

Source: UK Biobank PolyFun results for T2D (Weissbrod et al. 2020), one row per
SNP with columns CHR BP SNP A1 A2 beta_prior_var ... (positions are hg19).
Only `beta_prior_var` is used. It is the per-SNP prior causal effect variance
that PolyFun estimates from functional annotations with S-LDSC (leave-one-
chromosome-out). The PIP / posterior columns are UKB *results*, not priors, and
are ignored.

Conversion to CARMA format (same layout as the Evo2 prior files):
  SNP_ID        MVP variant ID, exactly as in {locus}.variants.tsv
  prior_weight  beta_prior_var / median(beta_prior_var of matched variants in
                the locus). So a typical variant gets 1.0, which is also the
                neutral weight finemap_CARMA_t2d.R gives to unmatched variants.
                Unmatched variants are written as NA (the R script fills 1.0).
  beta_prior_var, polyfun_snp, match_method   provenance columns

PolyFun's own fine-mapping makes prior causal probability proportional to
beta_prior_var within a locus, and a per-locus rescaling preserves those ratios.

Matching MVP variants to PolyFun rows (--match-on):
  auto      rsID if the variant file has rsIDs, otherwise position (default)
  rsid      match on rsID; when alleles are known on both sides they must agree
            (as an unordered pair, strand flips allowed). No liftover needed.
  position  match on chr:pos plus unordered alleles. MVP is GRCh38 and PolyFun
            UKB is hg19, so pass --liftover-chain hg38ToHg19.over.chain.gz
            (requires `pip install pyliftover`). The MVP variants are lifted, not
            the ~10M+ PolyFun rows.

Rerun safety:
  - Loci that already have a prior file (or a .nomatch marker) are skipped.
  - The big PolyFun file is read only if at least one locus still needs work,
    streamed in chunks and filtered to the keys we need.
  - Files are written to a temp name and renamed, so a killed job never leaves
    a half-written prior file.
  - If the overall match rate across pending loci is below --min-match-rate,
    nothing is written (a wrong ID scheme or build would otherwise silently
    produce near-uniform priors).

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
DEFAULT_POLYFUN = "/grand/GeomicVar/mconery/resources/polyfun/polyfun_results_disease_T2D.txt.gz"

PRIOR_SUFFIX = ".polyfun_prior_weights.tsv"
NOMATCH_SUFFIX = ".polyfun_prior_weights.nomatch"

# Candidate column names in the MVP variant files (matched case-insensitively)
RSID_COLS = ["rsid", "rs_id", "rsnum", "rs", "snp", "dbsnp_id", "dbsnp", "marker", "marker_id"]
CHR_COLS = ["chr", "chrom", "chromosome", "#chrom", "chr_name", "chrom_hg38"]
POS_COLS = ["pos", "bp", "position", "base_pair_location", "pos_hg38", "bp_hg38", "genpos"]
ALLELE_PAIRS = [
    ("ref", "alt"), ("a1", "a2"), ("allele1", "allele2"), ("effect_allele", "other_allele"),
    ("ea", "nea"), ("effect_allele", "non_effect_allele"), ("alt", "ref"),
]
SNPID_POS_RE = re.compile(r"^(?:chr)?([0-9]{1,2}|X|Y|MT|M)[:_](\d+)[:_]([ACGTN]+)[:_/]([ACGTN]+)$",
                          re.IGNORECASE)
RSID_RE = re.compile(r"^rs\d+$")
_COMP = str.maketrans("ACGTacgt", "TGCAtgca")


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def norm_chr(s: pd.Series) -> pd.Series:
    s = s.astype(str).str.strip().str.replace(r"^chr", "", regex=True, flags=re.IGNORECASE).str.upper()
    return s.replace({"23": "X", "M": "MT"})


def allele_key(a1: pd.Series, a2: pd.Series) -> pd.Series:
    """Unordered allele pair, e.g. ('G','A') -> 'A|G'."""
    a1 = a1.astype(str).str.upper()
    a2 = a2.astype(str).str.upper()
    return np.where(a1 <= a2, a1 + "|" + a2, a2 + "|" + a1)


def complement_key(key: pd.Series) -> pd.Series:
    parts = pd.Series(key).str.split("|", expand=True)
    c1 = parts[0].str.translate(_COMP)
    c2 = parts[1].str.translate(_COMP)
    return allele_key(c1, c2)


def atomic_write_tsv(df: pd.DataFrame, path: Path) -> None:
    fd, tmp = tempfile.mkstemp(dir=path.parent, prefix=f".{path.name}.", suffix=".tmp")
    os.close(fd)
    try:
        df.to_csv(tmp, sep="\t", index=False, na_rep="NA")
        os.replace(tmp, path)
    finally:
        if os.path.exists(tmp):
            os.remove(tmp)


def touch_atomic(path: Path, text: str) -> None:
    fd, tmp = tempfile.mkstemp(dir=path.parent, prefix=f".{path.name}.", suffix=".tmp")
    with os.fdopen(fd, "w") as f:
        f.write(text)
    os.replace(tmp, path)


def find_col(cols_lower: dict, candidates):
    for c in candidates:
        if c in cols_lower:
            return cols_lower[c]
    return None


# ---------------------------------------------------------------------------
# Parse MVP variant files into a common key table
# ---------------------------------------------------------------------------

def parse_variants(path: Path) -> pd.DataFrame:
    """Return SNP_ID plus whichever of rsid / chr / pos / akey can be found."""
    ss = pd.read_csv(path, sep="\t", dtype=str)
    if "SNP_ID" not in ss.columns:
        raise ValueError(f"{path}: no SNP_ID column")
    lower = {c.lower(): c for c in ss.columns}
    out = pd.DataFrame({"SNP_ID": ss["SNP_ID"]})

    # rsID: SNP_ID itself, or a dedicated column
    if ss["SNP_ID"].str.match(RSID_RE).mean() > 0.5:
        out["rsid"] = ss["SNP_ID"]
    else:
        for cand in RSID_COLS:
            col = lower.get(cand)
            if col is not None and col != "SNP_ID" and ss[col].astype(str).str.match(RSID_RE).mean() > 0.5:
                out["rsid"] = ss[col]
                break

    # Position + alleles: dedicated columns first, otherwise parse SNP_ID
    chr_col, pos_col = find_col(lower, CHR_COLS), find_col(lower, POS_COLS)
    a_cols = next(((lower[a], lower[b]) for a, b in ALLELE_PAIRS if a in lower and b in lower), None)
    parsed = ss["SNP_ID"].str.extract(SNPID_POS_RE)
    parsed_ok = parsed[0].notna().mean() > 0.5

    if chr_col and pos_col:
        out["chr"] = norm_chr(ss[chr_col])
        out["pos"] = pd.to_numeric(ss[pos_col], errors="coerce")
    elif parsed_ok:
        out["chr"] = norm_chr(parsed[0])
        out["pos"] = pd.to_numeric(parsed[1], errors="coerce")

    if a_cols:
        out["akey"] = allele_key(ss[a_cols[0]], ss[a_cols[1]])
    elif parsed_ok:
        out["akey"] = allele_key(parsed[2], parsed[3])

    if "akey" in out:
        out.loc[out["akey"].str.contains("NAN|NONE", regex=True, na=True), "akey"] = np.nan
    return out


def liftover_positions(df: pd.DataFrame, chain_file: str) -> pd.DataFrame:
    """Lift MVP (GRCh38) chr/pos to PolyFun build. Unliftable rows get pos=NaN."""
    try:
        from pyliftover import LiftOver
    except ImportError:
        sys.exit("ERROR: --liftover-chain needs pyliftover (pip install pyliftover).")
    lo = LiftOver(chain_file)
    new_chr, new_pos, strand = [], [], []
    for c, p in zip(df["chr"], df["pos"]):
        hit = lo.convert_coordinate(f"chr{c}", int(p) - 1) if pd.notna(p) else None
        if hit:
            new_chr.append(hit[0][0].replace("chr", "").upper())
            new_pos.append(hit[0][1] + 1)
            strand.append(hit[0][2])
        else:
            new_chr.append(np.nan); new_pos.append(np.nan); strand.append("+")
    df = df.copy()
    df["chr"] = norm_chr(pd.Series(new_chr, index=df.index)).where(pd.notna(new_chr))
    df["pos"] = new_pos
    if "akey" in df:
        minus = (np.array(strand) == "-") & df["akey"].notna().to_numpy()
        if minus.any():
            df.loc[minus, "akey"] = complement_key(df.loc[minus, "akey"]).tolist()
    return df


# ---------------------------------------------------------------------------
# Stream PolyFun, keeping only rows we can use
# ---------------------------------------------------------------------------

def load_polyfun(path: str, rsids=None, positions=None, chunksize=2_000_000) -> pd.DataFrame:
    usecols = ["CHR", "BP", "SNP", "A1", "A2", "beta_prior_var"]
    kept = []
    n_read = 0
    reader = pd.read_csv(path, sep=r"\s+", usecols=usecols, chunksize=chunksize,
                         dtype={"CHR": str, "BP": np.int64, "SNP": str, "A1": str, "A2": str,
                                "beta_prior_var": float})
    for chunk in reader:
        n_read += len(chunk)
        mask = np.zeros(len(chunk), dtype=bool)
        if rsids:
            mask |= chunk["SNP"].isin(rsids).to_numpy()
        if positions:
            chunk_chr = norm_chr(chunk["CHR"])
            key = chunk_chr + ":" + chunk["BP"].astype(str)
            mask |= key.isin(positions).to_numpy()
        if mask.any():
            kept.append(chunk.loc[mask])
        print(f"  ... scanned {n_read:,} PolyFun rows", file=sys.stderr, end="\r")
    print("", file=sys.stderr)
    pf = pd.concat(kept, ignore_index=True) if kept else pd.DataFrame(columns=usecols)
    pf["chr"] = norm_chr(pf["CHR"])
    pf["pos"] = pf["BP"].astype(float)
    pf["akey"] = allele_key(pf["A1"], pf["A2"])
    pf["akey_comp"] = complement_key(pf["akey"]) if len(pf) else pf["akey"]
    print(f"Kept {len(pf):,} of {n_read:,} PolyFun rows relevant to pending loci", file=sys.stderr)
    return pf


def match_locus(v: pd.DataFrame, pf: pd.DataFrame, how: str) -> pd.DataFrame:
    """Return v with beta_prior_var / polyfun_snp / match_method columns."""
    if how == "rsid":
        m = v.reset_index().merge(pf, left_on="rsid", right_on="SNP", how="inner",
                                  suffixes=("", "_pf"))
        akey_v = "akey" if "akey" in v else None
    else:
        m = v.dropna(subset=["chr", "pos"]).reset_index().merge(
            pf, on=["chr", "pos"], how="inner", suffixes=("", "_pf"))
        akey_v = "akey" if "akey" in v else None

    if len(m):
        if akey_v is not None:
            ok = (m[akey_v] == m["akey_pf"]) | (m[akey_v] == m["akey_comp"])
            # rsID mode: variants with unknown alleles can still match on rsID
            if how == "rsid":
                ok |= m[akey_v].isna()
            m = m[ok]
        elif how == "position":
            # No MVP alleles: only accept positions with a single PolyFun record
            m = m[~m.duplicated(subset=["index"], keep=False)]
        m = m.drop_duplicates(subset=["index"], keep="first").set_index("index")

    out = v.copy()
    out["beta_prior_var"] = np.nan
    out["polyfun_snp"] = pd.NA
    out["match_method"] = pd.NA
    if len(m):
        out.loc[m.index, "beta_prior_var"] = m["beta_prior_var"].astype(float)
        out.loc[m.index, "polyfun_snp"] = m["SNP"]
        out.loc[m.index, "match_method"] = how
    return out


def to_prior_table(matched: pd.DataFrame) -> pd.DataFrame:
    bpv = matched["beta_prior_var"].astype(float)
    pos = bpv[bpv > 0]
    if len(pos):
        # Guard against zero/negative variances before scaling
        bpv = bpv.where(bpv.isna() | (bpv > 0), pos.min())
        weight = bpv / pos.median()
    else:
        weight = bpv * np.nan
    return pd.DataFrame({
        "SNP_ID": matched["SNP_ID"],
        "prior_weight": weight,
        "beta_prior_var": matched["beta_prior_var"],
        "polyfun_snp": matched["polyfun_snp"],
        "match_method": matched["match_method"],
    })


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--polyfun-file", default=DEFAULT_POLYFUN)
    ap.add_argument("--loci-file", default=str(DEFAULT_LOCI_FILE))
    ap.add_argument("--sumstats-dir", default=str(DEFAULT_SUMSTATS_DIR))
    ap.add_argument("--out-dir", default=str(DEFAULT_OUT_DIR))
    ap.add_argument("--match-on", choices=["auto", "rsid", "position"], default="auto")
    ap.add_argument("--liftover-chain", default=None,
                    help="Chain file from the MVP build to the PolyFun build (e.g. hg38ToHg19.over.chain.gz)")
    ap.add_argument("--min-match-rate", type=float, default=0.5,
                    help="Abort without writing if the overall fraction of matched variants is below this")
    ap.add_argument("--force", action="store_true", help="Rebuild prior files that already exist")
    args = ap.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    sumstats_dir = Path(args.sumstats_dir)
    loci = pd.read_csv(args.loci_file, sep="\t", dtype={"chr": str})

    # 1) Which loci still need a prior file?
    pending = {}
    n_done = n_missing = 0
    for locus_id in loci["locus_id"]:
        prior_out = out_dir / f"{locus_id}{PRIOR_SUFFIX}"
        nomatch = out_dir / f"{locus_id}{NOMATCH_SUFFIX}"
        if not args.force and (prior_out.exists() or nomatch.exists()):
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

    # 2) Decide matching strategy (same for all loci, so behaviour is uniform)
    has_rsid = all("rsid" in v for v in pending.values())
    has_pos = all({"chr", "pos"} <= set(v.columns) for v in pending.values())
    how = args.match_on
    if how == "auto":
        how = "rsid" if has_rsid else ("position" if has_pos else None)
    if how is None or (how == "rsid" and not has_rsid) or (how == "position" and not has_pos):
        example = next(iter(pending.values()))
        sys.exit("ERROR: could not find rsIDs or chr/pos in the variant files for "
                 f"--match-on {args.match_on}. Columns found: {list(example.columns)}; "
                 f"example SNP_IDs: {example['SNP_ID'].head(3).tolist()}")
    if how == "position" and not args.liftover_chain:
        print("WARNING: matching on position with no --liftover-chain. MVP is GRCh38 and the "
              "UKB PolyFun file is hg19, so expect very few matches unless your variant "
              "positions are already hg19.", file=sys.stderr)
    print(f"Matching on: {how}", file=sys.stderr)

    if how == "position" and args.liftover_chain:
        pending = {k: liftover_positions(v, args.liftover_chain) for k, v in pending.items()}

    # 3) Stream PolyFun once, filtered to needed keys
    if how == "rsid":
        rsids = set().union(*(set(v["rsid"].dropna()) for v in pending.values()))
        pf = load_polyfun(args.polyfun_file, rsids=rsids)
    else:
        positions = set()
        for v in pending.values():
            ok = v.dropna(subset=["chr", "pos"])
            positions |= set(ok["chr"] + ":" + ok["pos"].astype(np.int64).astype(str))
        pf = load_polyfun(args.polyfun_file, positions=positions)

    # 4) Match every pending locus, then sanity-check before writing anything
    results, summary = {}, []
    for locus_id, v in pending.items():
        m = match_locus(v, pf, how)
        n, k = len(m), int(m["beta_prior_var"].notna().sum())
        results[locus_id] = m
        summary.append({"locus_id": locus_id, "n_variants": n, "n_matched": k,
                        "match_rate": k / n if n else 0.0, "match_method": how})
        if n and k / n < 0.5:
            print(f"NOTE: low PolyFun match rate for {locus_id}: {k}/{n}", file=sys.stderr)

    summ = pd.DataFrame(summary)
    overall = summ["n_matched"].sum() / max(summ["n_variants"].sum(), 1)
    print(f"Overall PolyFun match rate: {summ['n_matched'].sum():,}/{summ['n_variants'].sum():,} "
          f"({overall:.1%})", file=sys.stderr)
    if overall < args.min_match_rate:
        sys.exit(f"ERROR: overall match rate {overall:.1%} is below --min-match-rate "
                 f"{args.min_match_rate:.0%}. Nothing written. Check the variant ID scheme / genome "
                 f"build (try --match-on position --liftover-chain hg38ToHg19.over.chain.gz).")

    # 5) Write
    n_written = n_nomatch = 0
    for locus_id, m in results.items():
        if m["beta_prior_var"].notna().sum() == 0:
            touch_atomic(out_dir / f"{locus_id}{NOMATCH_SUFFIX}",
                         "No variants in this locus matched the PolyFun file.\n")
            n_nomatch += 1
            continue
        atomic_write_tsv(to_prior_table(m), out_dir / f"{locus_id}{PRIOR_SUFFIX}")
        n_written += 1

    summ_file = out_dir / "polyfun_match_summary.tsv"
    summ.to_csv(summ_file, sep="\t", index=False, mode="a", header=not summ_file.exists())
    print(f"Wrote {n_written} PolyFun prior files to {out_dir} ({n_nomatch} loci had no matches)",
          file=sys.stderr)


if __name__ == "__main__":
    main()
