#!/usr/bin/env bash
# Run one pipeline step and write its status row (dgva-extraction step-status) into status.tsv, and its state into
# the STATE file, so that a failed study is recorded and the run goes on.
#
#   run_step.sh <step> <study> <assembly or -> <attempt> <max attempts> <stats glob or -> <command> [arguments...]
#
# Environment: DGVA_EXTRACTION (the dgva-extraction executable), STEP_TIME_LIMIT (a timeout duration, e.g. 3h).
# Exit codes: 0 once the status is written; 75 for a database or network error with tries left, which the pipeline
# retries (the status is written only on the last try).
set -uo pipefail
step=$1 study=$2 assembly=$3 attempt=$4 max_attempts=$5 stats=$6
shift 6
[ "$study" = "-" ] && study=""
[ "$assembly" = "-" ] && assembly=""
[ "$stats" = "-" ] && stats=""

timeout "${STEP_TIME_LIMIT:-6h}" "$@" > step.log 2>&1
rc=$?

if [ $rc -ne 0 ] && [ "$attempt" -lt "$max_attempts" ] \
        && grep -qE 'DPY-(1001|4011|6005)|gaierror|ORA-03113|ORA-03135|ORA-12170|URLError|ConnectionError' step.log; then
    echo "$step $study $assembly: database or network error, try $attempt of $max_attempts" >&2
    exit 75
fi

"${DGVA_EXTRACTION}" step-status --study "$study" --assembly "$assembly" --step "$step" --exit-code $rc \
    --log step.log ${stats:+--stats "$stats"} --output status.tsv > /dev/null
tail -n +2 status.tsv | cut -f4 > STATE
cat status.tsv >&2
exit 0
