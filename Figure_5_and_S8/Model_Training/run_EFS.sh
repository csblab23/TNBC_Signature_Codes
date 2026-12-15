#!/bin/bash
#SBATCH --job-name=metasig_EFS
#SBATCH --cpus-per-task=30
#SBATCH --mem=64G
#SBATCH --time=72:00:00
#SBATCH --output=metasig_EFS_%j.out
#SBATCH --error=metasig_EFS_%j.err
# Cluster-specific options (partition, account, QoS, node) are not set here.
# Pass them when submitting, e.g.:
#   sbatch --partition=<partition> --account=<account> run_EFS.sh
# Conda environment: "metasig" by default; another one with CONDA_ENV=<name> sbatch ...
# Without SLURM: bash run_EFS.sh

set -Eeo pipefail
source "$(conda info --base)/etc/profile.d/conda.sh"
set +u; conda activate "${CONDA_ENV:-metasig}"; set -u
cd "${SLURM_SUBMIT_DIR:-$(dirname "$0")}"

EP=EFS
CFG=config_${EP}.yaml
NJOBS=${SLURM_CPUS_PER_TASK:-${NJOBS:-4}}

# preflight: fail in seconds, not hours
python -m py_compile metasig_pipeline.py metasig_models.py
python -c "import yaml, sksurv, lifelines, optuna" || { echo "python package missing in this environment" >&2; exit 2; }
Rscript -e 'suppressMessages({library(GSVA); library(singscore); library(GSEABase)}); cat("R packages ok\n")'
grep -q "/path/to" "$CFG" && { echo "Set data_dir / validation_dir / out_dir in $CFG first" >&2; exit 2; }
python - "$CFG" <<'PY'
import os, sys, yaml
c = yaml.safe_load(open(sys.argv[1]))
need = [os.path.join(c["data_dir"], c["training"][k]) for k in ("metadata", "expression", "scoring_expression")]
for v in c["validation"].values():
    need += [os.path.join(c["validation_dir"], v[k]) for k in ("unscaled_expr", "scoring_expr", "meta")]
pg = c["published_gene_sets"]
need += [os.path.join(c["data_dir"], pg[k]) for k in ("up_gmt", "down_gmt")]
for m in c["benchmarks"]["published"].values():
    need.append(os.path.join(c["validation_dir"], m["training"]))
    need += [os.path.join(c["validation_dir"], p) for p in m["validation"].values()]
miss = [p for p in need if not os.path.isfile(p)]
if miss:
    sys.exit("Missing input file(s):\n  " + "\n  ".join(miss))
print("all input files found")
PY

for s in data select freeze fit fitpub nested predict scoreprep rscore evaluate benchmark report; do
  echo "=== $(date '+%F %T') $EP stage $s ==="
  python -u metasig_pipeline.py --config "$CFG" --stage "$s" --n-jobs "$NJOBS"
done
