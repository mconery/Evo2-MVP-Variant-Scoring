#!/bin/bash
#PBS -l select=1:system=polaris
#PBS -l walltime=01:00:00
#PBS -l filesystems=grand:home
#PBS -q debug
#PBS -A GeomicVar
#PBS -N t2d_collation
#PBS -o /grand/GeomicVar/mconery/evo2_variant_scoring_mapping/collation/logs/collation.log
#PBS -e /grand/GeomicVar/mconery/evo2_variant_scoring_mapping/collation/logs/collation.err

###############################################################################
# Step 7: Collate CARMA fine-mapping results under all prior settings
# (uniform, Evo2, permuted Evo2, PolyFun) and compare with S11 mapping.
#
# Uses RSAIGE_GPU_V2 conda env, which has dplyr, readr, ggplot2, purrr,
# stringr and patchwork (all required by compare_finemapping.R).
#
# Prerequisites:
#   - Uniform and Evo2 CARMA runs complete (required)
#   - Permuted-Evo2 and PolyFun runs: used if present, skipped with a warning
#     if not. Rerun this job once they finish.
#   - PolyFun prior files in priors_polyfun/ (for the coverage metrics)
###############################################################################

BASE=/grand/GeomicVar/mconery/evo2_variant_scoring_mapping
REPO=/lus/grand/projects/GeomicVar/mconery/Evo2-MVP-Variant-Scoring
CONDA_BASE=/grand/GeomicVar/mconery/tools/miniconda3

mkdir -p ${BASE}/collation/logs ${BASE}/collation/plots

source ${CONDA_BASE}/etc/profile.d/conda.sh
conda activate RSAIGE_GPU_V2

echo "=== Step 7: Collation and comparison ===" >&2
for arm in without_priors with_priors with_permuted_priors with_polyfun_priors; do
    d=${BASE}/carma_results/${arm}
    n_done=$(find "${d}" -maxdepth 1 -name '*.carma.tsv' 2>/dev/null | wc -l)
    n_fail=$(find "${d}" -maxdepth 1 -name '*.carma.tsv.failed' 2>/dev/null | wc -l)
    printf "  %-22s %4d results, %d failed\n" "${arm}:" "${n_done}" "${n_fail}" >&2
done

Rscript ${REPO}/Evo2_Priors_FM/collation/compare_finemapping.R

echo "=== Collation complete ===" >&2
echo "Outputs in ${BASE}/collation/" >&2
