#!/usr/bin/env bash
# Runs the experiments of the manuscript (Sec. 5 and supplementary material) on one Linux machine, one process per
# core, each pinned to its core with taskset (BLAS in one thread: runner.jl).
#
#   experiments/run_all.sh 1    first session: indicators, matrices, composition of the time and all task files
#   experiments/run_all.sh 2    second session: task timing (repetition of the timed runs, Sec. 5.1)
#   experiments/run_all.sh 3    validation against the original code (original_results/), protocol :original: the tasks
#                               validation (sample of the main text), real_eps3, fronts, sensitivity, acceptance,
#                               family2, cauchy_budget and time_profile.jl; reports by analysis/validation.jl and
#                               analysis/validation_supplement.jl
#
# Environment: CPUS (cores, one process each; default the eight performance cores of an i9-12900K, "0 2 4 6 8 10 12
# 14"), JULIA (default julia), BCDMO_PROTOCOL (default current), WAIT_IDLE (default 1: start only after the 5-minute
# load average of the machine stays below 1 for 10 minutes). Logs: experiments/logs/ (not versioned). During the
# session, the load average and the processes of other users above 20% CPU are recorded every minute in
# experiments/results/load/session<1|2>.txt (versioned, summarized by analysis/section5.jl). Run from a git clone, so
# that every CSV line records the commit (common.jl, provenance).
set -euo pipefail
cd "$(dirname "$0")/.."
read -ra C <<< "${CPUS:-0 2 4 6 8 10 12 14}"
NW=${#C[@]}
J="${JULIA:-julia} --project=experiments"
export BCDMO_PROTOCOL=${BCDMO_PROTOCOL:-current}
LOG=experiments/logs/session$1
mkdir -p "$LOG" experiments/results/load

if [ "${WAIT_IDLE:-1}" = 1 ]; then
    echo "$(date +%FT%T) waiting for the machine to be idle"
    calm=0
    while [ "$calm" -lt 10 ]; do
        if awk -v l="$(cut -d' ' -f2 /proc/loadavg)" 'BEGIN { exit !(l < 1) }'; then calm=$((calm + 1)); else calm=0; fi
        sleep 60
    done
fi

# load monitor: date, load averages (1, 5, 15 min), processes of other users above 20% CPU (user:command:%CPU)
(
    while true; do
        echo "$(date +%FT%T) $(cut -d' ' -f1-3 /proc/loadavg) $(ps -eo user:32,pcpu,comm --no-headers |
            awk -v me="$(id -un)" '$1 != me && $2 > 20 { printf "%s:%s:%s ", $1, $3, $2 }')"
        sleep 60
    done
) >> "experiments/results/load/session$1.txt" &
MONITOR=$!
trap 'kill $MONITOR 2> /dev/null' EXIT

# run_tasks t1 t2 ...: each task file with NW workers in parallel; stops if a worker fails
run_tasks() {
    for t in "$@"; do
        echo "$(date +%FT%T) task $t"
        pids=()
        for w in $(seq 1 "$NW"); do
            taskset -c "${C[$((w - 1))]}" $J experiments/runner.jl "$t" "$w" "$NW" > "$LOG/$t-w$w.log" 2>&1 &
            pids+=($!)
        done
        for p in "${pids[@]}"; do wait "$p" || { echo "a worker of $t failed (logs in $LOG)"; exit 1; }; done
    done
}

case "$1" in
    1)
        echo "$(date +%FT%T) indicators, matrices, composition of the time"
        taskset -c "${C[0]}" $J experiments/indicator.jl > "$LOG/indicator.log" 2>&1    # downloads the matrices once
        taskset -c "${C[0]}" $J experiments/indicator.jl local > "$LOG/indicator_local.log" 2>&1 &
        p1=$!
        taskset -c "${C[1]}" $J experiments/time_profile.jl "$BCDMO_PROTOCOL" > "$LOG/time_profile.log" 2>&1 &
        p2=$!
        taskset -c "${C[2]}" $J experiments/matrices.jl > "$LOG/matrices.log" 2>&1 &
        p3=$!
        for p in $p1 $p2 $p3; do wait "$p" || { echo "indicators, matrices or time_profile failed (logs in $LOG)"; exit 1; }; done
        run_tasks rules scales competitors real nonconvex columns intro real_eps3 sensitivity acceptance family2 fronts \
                  cauchy_budget
        ;;
    2)
        run_tasks timing
        ;;
    3)
        export BCDMO_PROTOCOL=original
        echo "$(date +%FT%T) composition of the time (protocol original)"
        taskset -c "${C[0]}" $J experiments/time_profile.jl original > "$LOG/time_profile.log" 2>&1
        run_tasks validation real_eps3 fronts sensitivity acceptance family2 cauchy_budget
        ;;
    *)
        echo "usage: $0 1|2|3"; exit 1
        ;;
esac
echo "$(date +%FT%T) session $1 finished"
