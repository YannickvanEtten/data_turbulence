#!/bin/bash
# ---------------------------------------------------------------------------
# 32_box_value_quantiles.sbatch                  BOX-VALUE-Q-2026-12-10
#
# Object B (PLAN_quantile_trends.md): per year, season and diagnostic the
# cos(phi)-weighted percentiles of the diagnostic VALUES over Prosser's box,
# with the project's own weighted Hazen estimator, plus the exceedance share
# at the five thresholds. Read-only against the data.
#
# TWO SUBMISSIONS, ONE SCRIPT:
#   as an ARRAY (one task per year, 1979 + task id) -> per-year files on the share
#   WITHOUT --array (after the array)               -> merge, check, repo CSVs
#
# SUBMIT (login node, after git pull):
#   grep -l BOX-VALUE-Q-2026-12-10 jobs/32_box_value_quantiles.sbatch ada/box_value_quantiles.py
#   -> must list both
#   squeue -u yen230                    # nothing else reading the audit stores
#   mkdir -p logs
#   jid=$(sbatch --parsable --array=0-41%8 jobs/32_box_value_quantiles.sbatch)
#   sbatch --dependency=afterok:$jid --output=logs/bvq-merge-%j.out jobs/32_box_value_quantiles.sbatch
#
# PERIOD (analysis_period.py; PERIOD-2026-12-28). Default 1979-2020 as above.
# For 1979-2025 (needs jobs/33 with PERIOD=extended first, for the check):
#   jid=$(sbatch --parsable --export=ALL,PERIOD=extended --array=0-46%8 jobs/32_box_value_quantiles.sbatch)
#   sbatch --export=ALL,PERIOD=extended --dependency=afterok:$jid --output=logs/bvq-merge-%j.out jobs/32_box_value_quantiles.sbatch
# Years already on the share skip in seconds, so this computes 2021-2025 only.
# (Or --array=42-46%8 for just the new years; task i is year 1979 + i.)
#
# The %8 is written on the command line on purpose: an --array given to sbatch
# replaces the whole spec, and 8 is the per-user cap anyway (STATUS 11.9).
#
# BUDGET (per task): one year, the 21 diagnostics loaded one at a time
# (0.2 GB each), the weighted percentile sorts ~51 M values per diagnostic
# (measured 2.4 s per half year locally; ~5 GB working memory). Estimate
# 5-8 min a task, ~40 min for all 42 at 8 at a time. 12G / 30 min per task.
# If a task fails or times out: resubmit the same two commands; finished
# years skip in seconds.
#
# AFTERWARDS (results are committed from ADA):
#   git add cat_outputs/quantile/box_value_* logs/bvq-merge-<jobid>.out
#   git commit -m "box value quantiles (object B)" && git push
# ---------------------------------------------------------------------------
#SBATCH --job-name=cat-bvq
#SBATCH --partition=defq
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=12G
#SBATCH --time=00:30:00
#SBATCH --output=logs/bvq-%A_%a.out
#SBATCH --error=logs/bvq-%A_%a.out

set -uo pipefail

BASE=/scistor/SBE-EDS-ClimateKoopman/yen230
REPO=$BASE/data_turbulence
module load 2025
module load pixi
export PYTHONUNBUFFERED=1
cd "$REPO" || { echo "cannot cd to $REPO"; exit 1; }

# period -> filename suffix; must match analysis_period.py
PERIOD=${PERIOD:-replication}
case "$PERIOD" in
    replication) SUF="";            Y0=1979; Y1=2020 ;;
    extended)    SUF="_1979-2025";  Y0=1979; Y1=2025 ;;
    *) echo "!! unknown PERIOD=$PERIOD (replication | extended)"; exit 2 ;;
esac
grep -q analysis_period ada/box_value_quantiles.py || { echo "!! ada/box_value_quantiles.py has no --period support -- git pull first"; exit 3; }
echo "=== period $PERIOD ($Y0-$Y1), output suffix '${SUF}'"

echo "=== $(hostname) $(date -Is)  git $(git rev-parse --short HEAD)"
for f in jobs/32_box_value_quantiles.sbatch ada/box_value_quantiles.py ada/box_share_series.py calib_weighted_percentile.py; do
    [ -f "$f" ] || { echo "!! $f missing -- git pull first"; exit 3; }
    echo "    $(sha256sum "$f")"
done
grep -q BOX-VALUE-Q-2026-12-10 ada/box_value_quantiles.py || { echo "!! old ada/box_value_quantiles.py -- git pull first"; exit 3; }

if [ -n "${SLURM_ARRAY_TASK_ID:-}" ]; then
    YEAR=$((Y0 + SLURM_ARRAY_TASK_ID))
    echo "=== task $SLURM_ARRAY_TASK_ID -> year $YEAR"
    pixi run python ada/box_value_quantiles.py --year "$YEAR" --period "$PERIOD"
else
    echo "=== merge"
    for s in light light_to_moderate moderate moderate_to_severe severe; do
        f=cat_outputs/final/per_diagnostic_annual_${s}_audit${SUF}_series.csv
        [ -f "$f" ] || { echo "!! $f missing: the check cannot run -- git pull first, or run jobs/33 with PERIOD=$PERIOD"; exit 3; }
    done
    pixi run python ada/box_value_quantiles.py --merge --period "$PERIOD"
fi
st=$?
echo "=== exit=$st at $(date -Is)"
exit $st
