"""
Step 6b: Generate CARMA commands for all T2D EUR loci that have both an LD
matrix and a variant sumstats file, under four prior settings:

  1. uniform          -> carma_results/without_priors/{locus}.carma.tsv
  2. Evo2             -> carma_results/with_priors/{locus}.carma.tsv
  3. permuted Evo2    -> carma_results/with_permuted_priors/{locus}.perm{r}.carma.tsv
  4. PolyFun (UKB)    -> carma_results/with_polyfun_priors/{locus}.carma.tsv

The uniform and Evo2 output folders keep their original names, so runs that
already finished are reused rather than redone.

Permuted Evo2: the Evo2 prior file is shuffled inside finemap_CARMA_t2d.R
(--permute-priors) after the weights are aligned to the analysed variants.
Each locus/replicate gets a fixed seed derived from the locus ID, so reruns
reproduce the same permutation. Set N_PERMUTATIONS > 1 for extra replicates.

PolyFun priors come from generate_polyfun_priors.py (run it first).

Rerun safety: a command is only written if its output does not exist yet.
Runs that failed after all CARMA retries leave {out}.failed and are not
requeued unless you pass --retry-failed.

Output:
  {BASE}/carma_results/scripts/carma_commands.txt  -- one command per line
"""

import argparse
import shlex
import sys
import zlib
from pathlib import Path

import pandas as pd

BASE = "/grand/GeomicVar/mconery/evo2_variant_scoring_mapping"
LOCI_FILE = Path(BASE) / "loci_definition" / "t2d_eur_loci.tsv"
LD_DIR = Path(BASE) / "ld_matrices" / "results"
SUMSTATS_DIR = Path(BASE) / "variant_lists"
PRIORS_DIR = Path(BASE) / "priors"
POLYFUN_PRIORS_DIR = Path(BASE) / "priors_polyfun"

OUT_NO_PRIOR = Path(BASE) / "carma_results" / "without_priors"
OUT_WITH_PRIOR = Path(BASE) / "carma_results" / "with_priors"
OUT_PERMUTED = Path(BASE) / "carma_results" / "with_permuted_priors"
OUT_POLYFUN = Path(BASE) / "carma_results" / "with_polyfun_priors"
SCRIPTS_DIR = Path(BASE) / "carma_results" / "scripts"
COMMANDS_FILE = SCRIPTS_DIR / "carma_commands.txt"

REPO = "/lus/grand/projects/GeomicVar/mconery/Evo2-MVP-Variant-Scoring"
R_SCRIPT = f"{REPO}/Evo2_Priors_FM/carma/finemap_CARMA_t2d.R"

INPUT_ALPHA = 0.1
N_PERMUTATIONS = 1          # permutation replicates per locus
PERMUTE_BASE_SEED = 20261206


def permute_seed(locus_id: str, rep: int) -> int:
    """Stable per-locus/replicate seed that fits in an R integer."""
    return zlib.crc32(f"{PERMUTE_BASE_SEED}:{locus_id}:{rep}".encode()) % 2147483646 + 1


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--retry-failed", action="store_true",
                    help="Requeue runs that previously failed (have a .failed marker)")
    args = ap.parse_args()

    for d in [OUT_NO_PRIOR, OUT_WITH_PRIOR, OUT_PERMUTED, OUT_POLYFUN, SCRIPTS_DIR]:
        d.mkdir(parents=True, exist_ok=True)

    loci = pd.read_csv(LOCI_FILE, sep="\t", dtype={"chr": str})

    commands = []
    counts = {"missing_inputs": 0, "complete": 0, "failed_skipped": 0,
              "no_evo2_prior": 0, "no_polyfun_prior": 0}
    queued = {"uniform": 0, "evo2": 0, "permuted": 0, "polyfun": 0}

    def queue(arm, out_file, extra_args):
        if out_file.exists():
            counts["complete"] += 1
            return
        failed = Path(str(out_file) + ".failed")
        if failed.exists() and not args.retry_failed:
            counts["failed_skipped"] += 1
            return
        base = ["Rscript", R_SCRIPT, str(sumstats), str(vcor1), str(out_file)]
        commands.append(" ".join(shlex.quote(x) for x in base + extra_args))
        queued[arm] += 1

    for _, row in loci.iterrows():
        locus_id = row["locus_id"]

        vcor1 = LD_DIR / f"{locus_id}.unphased.vcor1"
        sumstats = SUMSTATS_DIR / f"{locus_id}.variants.tsv"
        evo2_prior = PRIORS_DIR / f"{locus_id}.prior_weights.tsv"
        polyfun_prior = POLYFUN_PRIORS_DIR / f"{locus_id}.polyfun_prior_weights.tsv"

        if not vcor1.exists() or not Path(str(vcor1) + ".vars").exists():
            print(f"SKIP (no LD matrix): {locus_id}", file=sys.stderr)
            counts["missing_inputs"] += 1
            continue
        if not sumstats.exists():
            print(f"SKIP (no sumstats): {locus_id}", file=sys.stderr)
            counts["missing_inputs"] += 1
            continue

        # 1) Uniform
        queue("uniform", OUT_NO_PRIOR / f"{locus_id}.carma.tsv", [])

        # 2) Evo2 and 3) permuted Evo2
        if evo2_prior.exists():
            prior_args = ["--use-priors", "--prior-file", str(evo2_prior),
                          "--input-alpha", str(INPUT_ALPHA)]
            queue("evo2", OUT_WITH_PRIOR / f"{locus_id}.carma.tsv", prior_args)
            for r in range(1, N_PERMUTATIONS + 1):
                queue("permuted", OUT_PERMUTED / f"{locus_id}.perm{r}.carma.tsv",
                      prior_args + ["--permute-priors",
                                    "--permute-seed", str(permute_seed(locus_id, r))])
        else:
            print(f"NOTE: no Evo2 prior file for {locus_id}; Evo2 and permuted runs not queued",
                  file=sys.stderr)
            counts["no_evo2_prior"] += 1

        # 4) PolyFun
        if polyfun_prior.exists():
            queue("polyfun", OUT_POLYFUN / f"{locus_id}.carma.tsv",
                  ["--use-priors", "--prior-file", str(polyfun_prior),
                   "--input-alpha", str(INPUT_ALPHA)])
        else:
            print(f"NOTE: no PolyFun prior file for {locus_id}; PolyFun run not queued "
                  f"(run generate_polyfun_priors.py first)", file=sys.stderr)
            counts["no_polyfun_prior"] += 1

    # Write atomically so a running job never reads a half-written list
    tmp = COMMANDS_FILE.with_suffix(".txt.tmp")
    with open(tmp, "w") as f:
        f.write("".join(c + "\n" for c in commands))
    tmp.replace(COMMANDS_FILE)

    print(
        f"Written {len(commands)} CARMA commands to {COMMANDS_FILE}\n"
        f"  queued: {queued['uniform']} uniform, {queued['evo2']} Evo2, "
        f"{queued['permuted']} permuted Evo2, {queued['polyfun']} PolyFun\n"
        f"  skipped: {counts['complete']} already complete, "
        f"{counts['failed_skipped']} previously failed (use --retry-failed), "
        f"{counts['missing_inputs']} loci missing LD/sumstats\n"
        f"  loci without priors: {counts['no_evo2_prior']} Evo2, "
        f"{counts['no_polyfun_prior']} PolyFun",
        file=sys.stderr,
    )


if __name__ == "__main__":
    main()
