#!/bin/bash
# ---------------------------------------------------------------------------
# 31_box_share_series.sbatch                     BOX-SHARE-2026-12-09
#
# The one ADA reduction for the quantile-trend analysis
# (PLAN_quantile_trends.md, object A). Reads the 504 audit stores once and
# writes, for every 3-hourly step 1979-2020, the cos(phi)-weighted share of
# the Prosser box above threshold: 21 diagnostics + ensemble x 5 severities.
# Read-only against the data.
#
# WRITES
#   $BASE/derived/box_share_audit/box_share_<year>.npz        42 files, ~3 MB each
#   $BASE/derived/box_share_audit/box_share_per_diagnostic_audit.npz
#   cat_outputs/quantile/box_share_ensemble_audit.npz          the file for local work
#   cat_outputs/quantile/annual_mean_check_audit.csv           the built-in check
#
# BUILT-IN CHECK: the yearly means must reproduce
# cat_outputs/final/per_diagnostic_annual_<sev>_audit_series.csv (job 1124312)
# to 1e-8 for all 21 + ensemble, 5 severities, 42 years. Exit 4 if not.
#
# BUDGET: the same load as job 1124312 step 2 (29-31 s a year, peak RSS
# 6.3 GB on node220), plus ~0.6 GB of per-step work arrays. Estimate
# 25-30 min. 16G and 1 h are honest, not rounded up (STATUS 11.9: memory is
# the lever on time-to-start; short walltimes get backfilled).
# Resumable per year: if it times out, resubmit the same command.
# Nothing else should be reading derived/north_atlantic_audit while this runs
# (three concurrent readers cost 54 %, RESULT_full_trend_42yr 6).
#
# PERIOD (analysis_period.py; PERIOD-2026-12-28)
#   default            1979-2020, file names as above (the replication / note)
#   PERIOD=extended    1979-2025: outputs get the suffix _1979-2025, e.g.
#                      cat_outputs/quantile/box_share_ensemble_audit_1979-2025.npz.
#                      Per-year files are shared, so only 2021-2025 are computed.
#                      Needs the 1979-2025 annual series first (jobs/33), because
#                      the built-in check compares against it:
#     sbatch --export=ALL,PERIOD=extended jobs/33_annual_series.sbatch
#     sbatch --export=ALL,PERIOD=extended jobs/31_box_share_series.sbatch
#
# BEFORE SUBMITTING (verify the file on ADA, not the commit):
#   cd $BASE/data_turbulence && git pull
#   grep -l BOX-SHARE-2026-12-09 jobs/31_box_share_series.sbatch ada/box_share_series.py
#   -> must list both files
#   squeue -u yen230          # nothing else on the audit stores
#   mkdir -p logs && sbatch jobs/31_box_share_series.sbatch
#
# AT 60 SECONDS:  head -30 logs/box-share-<jobid>.out
#   -> git revision, two sha256 sums, "pairing OK", then one line per year.
#
# AFTERWARDS (results are committed from ADA):
#   git add cat_outputs/quantile logs/box-share-<jobid>.out
#   git commit -m "box share series for quantile trends (job <jobid>)" && git push
# ---------------------------------------------------------------------------
#SBATCH --job-name=cat-boxshare
#SBATCH --partition=defq
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=logs/box-share-%j.out
#SBATCH --error=logs/box-share-%j.out

set -uo pipefail

BASE=/scistor/SBE-EDS-ClimateKoopman/yen230
REPO=$BASE/data_turbulence
SERIES=derived/north_atlantic_audit
THRESHOLDS=$BASE/calibration/thresholds_2026-09-11.json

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
NEED=$(( (Y1 - Y0 + 1) * 12 ))
grep -q analysis_period ada/box_share_series.py || { echo "!! ada/box_share_series.py has no --period support -- git pull first"; exit 3; }

echo "=== step 0: configuration on $(hostname) at $(date -Is) ==="
echo "    git     $(git rev-parse --short HEAD) $(git log -1 --format=%cd --date=iso)"
echo "    period  $PERIOD ($Y0-$Y1), output suffix '${SUF}'"
echo "    series  $BASE/$SERIES ($(ls -d $BASE/$SERIES/*.zarr 2>/dev/null | wc -l) stores, need >= $NEED)"
echo "    thresh  $THRESHOLDS"
for f in jobs/31_box_share_series.sbatch ada/box_share_series.py; do
    if ! grep -q BOX-SHARE-2026-12-09 "$f" 2>/dev/null; then
        echo "!! $f is missing or is not the 2026-12-09 version -- git pull first"; exit 3
    fi
    echo "    $(sha256sum "$f")"
done
for s in light light_to_moderate moderate moderate_to_severe severe; do
    f=cat_outputs/final/per_diagnostic_annual_${s}_audit${SUF}_series.csv
    [ -f "$f" ] || { echo "!! $f missing: the built-in check cannot run -- git pull first, or run jobs/33 with PERIOD=$PERIOD"; exit 3; }
done
echo "    other jobs of $USER: $(squeue -h -u "$USER" | grep -v "$SLURM_JOB_ID" | wc -l)"
echo "    share   $(df -h $BASE | awk 'NR==2 {print $3" used of "$2}')"

echo; echo "=== step 1: box share per step, $Y0-$Y1  $(date -Is) ==="
s1=$(date +%s)
pixi run python ada/box_share_series.py --base "$BASE" \
    --derived-subdir "$SERIES" --thresholds "$THRESHOLDS" --period "$PERIOD"
st=$?
echo "=== exit=$st in $(( ($(date +%s) - s1) / 60 )) min at $(date -Is) ==="
ls -la cat_outputs/quantile/ 2>/dev/null
if [ $st -eq 0 ]; then
    echo "    bring back: git add cat_outputs/quantile logs/box-share-${SLURM_JOB_ID}.out"
else
    echo "    exit 2 = refused (pairing / changed config), 4 = check FAILED: read the CHECK block"
fi
exit $st
