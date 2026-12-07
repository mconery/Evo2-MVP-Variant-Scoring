#!/bin/bash
#PBS -l select=1:system=polaris
#PBS -l walltime=48:00:00
#PBS -l filesystems=grand:home
#PBS -q capacity
#PBS -A GeomicVar
#PBS -N carma_t2d
#PBS -o /grand/GeomicVar/mconery/evo2_variant_scoring_mapping/carma_results/logs/carma.log
#PBS -e /grand/GeomicVar/mconery/evo2_variant_scoring_mapping/carma_results/logs/carma.err

###############################################################################
# Step 6c: Run all CARMA fine-mapping commands in parallel on a single Polaris
# CPU node, for four prior settings: uniform, Evo2, permuted Evo2, PolyFun.
#
# Prerequisites (on a login node, in an env with pandas):
#   python carma/generate_polyfun_priors.py      # once; skips loci already done
#   python carma/generate_carma_commands.py      # lists only unfinished runs
#
# Rerunning after a crash or walltime kill: rerun generate_carma_commands.py,
# then resubmit. Finished outputs are never requeued, partial outputs cannot
# exist (atomic writes), and runs that failed CARMA's retries are skipped
# unless you pass --retry-failed to the generator.
###############################################################################

BASE=/grand/GeomicVar/mconery/evo2_variant_scoring_mapping
COMMANDS_FILE=${BASE}/carma_results/scripts/carma_commands.txt
LOG_DIR=${BASE}/carma_results/logs
CONDA_BASE=/grand/GeomicVar/mconery/tools/miniconda3

mkdir -p ${LOG_DIR}

if [ ! -f "${COMMANDS_FILE}" ]; then
    echo "ERROR: Commands file not found: ${COMMANDS_FILE}" >&2
    echo "Run: python carma/generate_carma_commands.py" >&2
    exit 1
fi

N_COMMANDS=$(grep -c . "${COMMANDS_FILE}")
if [ "${N_COMMANDS}" -eq 0 ]; then
    echo "Nothing to do: commands file is empty (all runs complete or skipped)." >&2
    exit 0
fi

# Activate CARMA conda environment
source ${CONDA_BASE}/etc/profile.d/conda.sh
conda activate carma_env

# One thread per R process: 32 workers each spawning a full BLAS thread pool
# would oversubscribe the node.
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

echo "Running ${N_COMMANDS} CARMA commands ..." >&2

# Each CARMA run is single-threaded; Polaris CPU node has 32 cores.
# ~105 loci x 4 prior settings = ~420 runs on a fresh start.
PARALLEL_JOBS=32
JOBLOG=${LOG_DIR}/parallel_joblog_${PBS_JOBID:-manual}.tsv

if command -v parallel &>/dev/null; then
    parallel --jobs ${PARALLEL_JOBS} --eta --joblog "${JOBLOG}" < "${COMMANDS_FILE}"
else
    # -d '\n' : one command per line, no xargs quote processing
    xargs -d '\n' -P ${PARALLEL_JOBS} -I{} bash -c '{}' < "${COMMANDS_FILE}"
fi

echo "CARMA runs complete." >&2

# Report completion
for arm in without_priors with_priors with_permuted_priors with_polyfun_priors; do
    d=${BASE}/carma_results/${arm}
    n_done=$(find "${d}" -maxdepth 1 -name '*.carma.tsv' 2>/dev/null | wc -l)
    n_fail=$(find "${d}" -maxdepth 1 -name '*.carma.tsv.failed' 2>/dev/null | wc -l)
    echo "  ${arm}: ${n_done} complete, ${n_fail} failed" >&2
done
