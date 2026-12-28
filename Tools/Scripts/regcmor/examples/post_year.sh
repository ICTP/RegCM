#!/bin/bash
# Example of year-by-year post-processing of a long RegCM run, used in
# the EUR-12 ERA5 test on Leonardo (2026-12): submit it once per complete
# simulated year, for example from the restart chain job.
#  1. regcmor: CORDEX-CMIP6 archive files of the year in CORDEX/
#  2. optional evaluation step ($EXTRA, run with YEAR as argument), here
#     the remap of selected CORDEX files to an evaluation grid
#  3. if both succeeded, the raw ATM, SRF, RAD and STS files of the year
#     are deleted, except December (needed by regcmor for the 00:00 record
#     of 1 January of the next year), and the December files of the year
#     before if that year was post-processed. Restart files are kept only
#     for 1 January; CLM history files are all kept.
# Usage: post_year.sh YEAR   (in a batch job, one node is enough)
# Set the variables below for your run.
set -e
Y=$1
R=${RUNDIR:-/path/to/run}      # holds output/, CORDEX/ and eval/
CONFIG=${CONFIG:-eval/regcmor.yaml}  # regcmor configuration, relative to R
PREFIX=${PREFIX:-EUR-12}       # RegCM output file prefix
EXTRA=${EXTRA:-}               # optional script run as: bash $EXTRA YEAR
MINFILES=${MINFILES:-400}      # fewer CORDEX files: raw output is kept
cd $R
mkdir -p eval
export HDF5_USE_FILE_LOCKING=FALSE
log() { echo "$(date +%m-%d_%H:%M) post $Y: $*" | tee -a $R/eval/post.status; }
if [ ! -f eval/cmor_done_$Y ]; then
  python3 -m regcmor $CONFIG --workers ${WORKERS:-32} \
    --set "input.years=[$Y,$Y]" > eval/cmor_$Y.log 2>&1 \
    || { log "regcmor FAILED (eval/cmor_$Y.log)"; exit 1; }
  if grep -q " ERROR " eval/cmor_$Y.log; then
    log "regcmor errors (eval/cmor_$Y.log), raw output kept"
    exit 1
  fi
  touch eval/cmor_done_$Y
fi
n=$(find CORDEX -name "*_${Y}*.nc" | wc -l)
log "regcmor done, $n files"
if [ $n -lt $MINFILES ]; then
  log "too few CORDEX files, raw output kept"
  exit 1
fi
if [ -n "$EXTRA" ] && [ ! -f eval/extra_done_$Y ]; then
  bash $EXTRA $Y || { log "$EXTRA FAILED"; exit 1; }
  touch eval/extra_done_$Y
  log "$EXTRA done"
fi
for m in 01 02 03 04 05 06 07 08 09 10 11; do
  for t in ATM SRF RAD STS; do
    rm -f output/${PREFIX}_$t.$Y${m}0100.nc
  done
done
p=$((Y-1))
if [ -f eval/cmor_done_$p ]; then
  for t in ATM SRF RAD STS; do
    rm -f output/${PREFIX}_$t.${p}120100.nc
  done
fi
newest=$(ls output/${PREFIX}_SAV.*.nc | sort | tail -1)
for m in 02 03 04 05 06 07 08 09 10 11 12; do
  d=$Y${m}0100
  [ "$newest" = "output/${PREFIX}_SAV.$d.nc" ] && continue
  c=output/${PREFIX}.clm.regcm
  rm -f output/${PREFIX}_SAV.$d.nc $c.r.$d.nc $c.rh0.$d.nc $c.rh1.$d.nc
done
log "raw output deleted (December and 1 January restart kept)"
