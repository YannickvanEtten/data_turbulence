#!/bin/bash
# ---------------------------------------------------------------------------
# 33_annual_series.sbatch                        PERIOD-2026-12-28
#
# The annual per-diagnostic series and fits (all 21 + ensemble, 5 severities)
# for ONE analysis period, without the rest of jobs/27 (sweep, tail profile,
# Prosser scorecard -- those are replication checks and stay on 1979-2020).
# Same script as jobs/27 step 2: ada/per_diagnostic_all_severities.py.
#
# PERIOD (analysis_period.py)
#   default            1979-2020 -> cat_outputs/final/per_diagnostic_annual_<sev>_audit.csv
#                      (the existing replication files; rerunning reproduces them)
#   PERIOD=extended    1979-2025 -> cat_outputs/final/per_diagnostic_annual_<sev>_audit_1979-2025.csv
#                                   + ..._audit_1979-2025_series.csv, finite_fraction_annual_audit_1979-2025.csv
#   The replication files are never overwritten by an extended run.
#
# THIS IS STEP 1 OF THE EXTENDED CHAIN, because jobs/31 and jobs/32 check
# against this series:
#   mkdir -p logs
#   a=$(sbatch --parsable --export=ALL,PERIOD=extended jobs/33_annual_series.sbatch)
#   b=$(sbatch --parsable --export=ALL,PERIOD=extended --dependency=afterok:$a jobs/31_box_share_series.sbatch)
#   c=$(sbatch --parsable --export=ALL,PERIOD=extended --dependency=afterok:$b --array=0-46%8 jobs/32_box_value_quantiles.sbatch)
#   sbatch --export=ALL,PERIOD=extended --dependency=afterok:$c --output=logs/bvq-merge-%j.out jobs/32_box_value_quantiles.sbatch
#
# BUDGET: job 1124312 step 2 measured ~30 s a year and 6.3 GB peak for 42
# years; 47 years ~25 min. 16G / 1 h. Checkpointed per year: if it times out,
# resubmit the same command.
#
# AFTERWARDS (results are committed from ADA):
#   git add cat_outputs/final/*_1979-2025* logs/annual-<jobid>.out
#   git commit -m "annual series 1979-2025 (job <jobid>)" && git push
# ---------------------------------------------------------------------------
#SBATCH --job-name=cat-annual
#SBATCH --partition=defq
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=logs/annual-%j.out
#SBATCH --error=logs/annual-%j.out

set -uo pipefail

BASE=/scistor/SBE-EDS-ClimateKoopman/yen230
REPO=$BASE/data_turbulence
SERIES=derived/north_atlantic_audit
THRESHOLDS=$BASE/calibration/thresholds_2026-09-11.json

module load 2025
module load pixi
export PYTHONUNBUFFERED=1
cd "$REPO" || { echo "cannot cd to $REPO"; exit 1; }
mkdir -p cat_outputs/final

# period -> filename suffix; must match analysis_period.py
PERIOD=${PERIOD:-replication}
case "$PERIOD" in
    replication) SUF="";            Y0=1979; Y1=2020 ;;
    extended)    SUF="_1979-2025";  Y0=1979; Y1=2025 ;;
    *) echo "!! unknown PERIOD=$PERIOD (replication | extended)"; exit 2 ;;
esac

echo "=== configuration on $(hostname) at $(date -Is) ==="
echo "    git     $(git rev-parse --short HEAD) $(git log -1 --format=%cd --date=iso)"
echo "    period  $PERIOD ($Y0-$Y1), output suffix '${SUF}'"
grep -q analysis_period ada/per_diagnostic_all_severities.py || { echo "!! ada/per_diagnostic_all_severities.py has no --period support -- git pull first"; exit 3; }
missing=0
for y in $(seq $Y0 $Y1); do for m in 01 02 03 04 05 06 07 08 09 10 11 12; do
    [ -d "$BASE/$SERIES/diagnostics_na_${y}-${m}.zarr" ] || { echo "!! missing store ${y}-${m}"; missing=$((missing + 1)); }
done; done
[ $missing -eq 0 ] || { echo "!! $missing monthly stores missing for $Y0-$Y1. Refusing."; exit 3; }
echo "    stores  all $(( (Y1 - Y0 + 1) * 12 )) months of $Y0-$Y1 present"

s0=$(date +%s)
pixi run python ada/per_diagnostic_all_severities.py --base "$BASE" \
    --derived-subdir "$SERIES" --thresholds "$THRESHOLDS" \
    --outdir cat_outputs/final --period "$PERIOD"
st=$?
echo "=== exit=$st in $(( ($(date +%s) - s0) / 60 )) min at $(date -Is) ==="
ls -la cat_outputs/final/*audit${SUF}* 2>/dev/null
exit $st
