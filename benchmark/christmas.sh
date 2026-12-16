#!/bin/bash
# =====================================================================
# christmas.sh - run the outstanding benchmarks unattended for a fortnight
#
#   cd HENDOS/benchmark
#   nohup ./christmas.sh >& christmas.log &          (tcsh)
#
# and walk away. To see how it is getting on (from anywhere):
#   cat results/christmas/status.txt
#
# What it does
#   0. builds hermite and makeics once, makes every test's initial conditions
#      and runs each code's check once. A code that cannot be found, does not
#      run, or whose units or snapshots are wrong has its jobs dropped (the rest
#      go on); one that fails the check only on accuracy (energy, or agreement
#      with HENDOS) is noted as a WARNING in the log and its jobs run;
#   1. works down the job list below, NJOBS jobs at a time (one core each),
#      most important first, so whatever is still unfinished when you come
#      back is the least important. Each job is one test of one set for
#      one seed (one call of run_benchmarks.sh).
#
# It is safe to stop and start again: run the same command and it carries on
# (finished runs are not run again; a run that was stopped part way is
# started again from its beginning). A power cut or reboot stops it, and it
# does NOT restart by itself.
#
# A job that runs longer than its limit (the last column of the list) is
# killed, so one run that gets stuck cannot hold a core for the whole
# fortnight; it is marked 'timeout' and not tried again (TRYTIMEOUTS=1 to
# try them again).
#
# The run of multiples_nbody6 started on 11 December (in the old copy of
# HENDOS, OLD below) may still be going. If it is, this script leaves it
# alone, uses one core fewer while it runs, and does not start NBODY6
# multiples jobs until it has finished. It then copies the old copy's finished
# results and initial conditions into this one (nothing is copied over
# anything that is already here), so nothing is run twice and every code
# sees the same stars.
#
# Settings, given in front of the command (tcsh: env NJOBS=3 ./christmas.sh)
#   NJOBS    jobs at once, one core each          [4, or the number of cores if fewer]
#   PETAR    the PeTar executable                 [$D/petar/bin/petar]
#   NBODY6   the patched NBODY6                   [$D/nbody6_bench/Ncode/nbody6]
#   OLD      the old copy of HENDOS, whose results are taken in [$D/hendos/HENDOS]
#   NICE     niceness of the jobs                 [10]
#   MAKE     0 = use the hermite and makeics already built  [1]
#   JOBSFILE a file of job lines (set test seed hours) to run instead of the list below
#   POLL     seconds between looks at the jobs    [60]
#   with D = /local/spg/backed_up_on_astro3
#
# Wall times: with NJOBS runs at once the machine is busy, so each run is a
# little slower than it would be alone (shared memory and caches); that is
# true for every code alike, so the comparisons stand, but quote absolute
# times from these runs with care.
# =====================================================================
set -u
cd "$(dirname "$0")"
BENCH=$(pwd)
D=/local/spg/backed_up_on_astro3
NCORES=$(nproc 2>/dev/null || echo 4)
NJOBS=${NJOBS:-$(( NCORES < 4 ? NCORES : 4 ))}
export PETAR=${PETAR:-$D/petar/bin/petar}
export NBODY6=${NBODY6:-$D/nbody6_bench/Ncode/nbody6}
OLD=${OLD:-$D/hendos/HENDOS}
NICE=${NICE:-10}
TRYTIMEOUTS=${TRYTIMEOUTS:-0}
MAKE=${MAKE:-1}
POLL=${POLL:-60}
JOBSFILE=${JOBSFILE:-}
CX="$BENCH/results/christmas"            # this script's own files
mkdir -p "$CX/logs"
STATUS="$CX/status.txt"

# ---- the job list, most important first:  set  test  seeds  hours-limit
# >>> CHANGE HERE to change what is run, or its order
jobs_list() {
    local s
    # PeTar's tree step on the quick Plummer spheres (minutes)
    for s in 1 2 3; do echo "quick_petar 1 $s 6"; done
    # the 1k multiples, the loose settings of each code, seed by seed
    for s in $(seq 1 20); do
        echo "multiples_nbody6 1 $s 12"           # (seeds 1-8 done: at most 3 h for both
                                                  #  ETAIs; seed 9 stalled for days, 16 Dec)
        echo "multiples_hendos_gg 1 $s 30"        # HENDOS eta 0.02, with GGMERGE
        echo "multiples_petar 1 $s 48"            # PeTar, its own tree step
    done
    # then the tight settings (convergence)
    for s in $(seq 1 20); do
        echo "multiples_hendos_gg 2 $s 48"        # HENDOS eta 0.01
        echo "multiples_petar 2 $s 72"            # PeTar, tree step / 4, AR 1e-10
    done
    # larger N: 2k stars (10 seeds), then 4k (5 seeds)
    for s in $(seq 1 10); do echo "mult2k_hendos 1 $s 96"; echo "mult2k_petar 1 $s 96"; done
    for s in 1 2 3 4 5; do echo "mult4k_hendos 1 $s 200"; echo "mult4k_petar 1 $s 200"; done
    # the 1k multiples to 10 Myr with HENDOS
    for s in $(seq 1 10); do echo "long_hendos 1 $s 60"; done
}

log() { echo "$(date '+%Y-%m-%d %H:%M')  $*" | tee -a "$CX/driver.log"; }

# only one copy of this script at a time
if [ -f "$CX/lock" ] && kill -0 "$(cat "$CX/lock")" 2>/dev/null; then
    echo "christmas.sh is already running (pid $(cat "$CX/lock")); see $STATUS"; exit 1
fi
echo $$ > "$CX/lock"
trap 'rm -f "$CX/lock"' EXIT

oldrunning() { pgrep -f 'run_benchmarks\.sh multiples_nbody6$' > /dev/null 2>&1; }

# take in the old copy's finished results and initial conditions (never
# over anything already here)
takeold() {
    [ -d "$OLD/benchmark/results" ] || return 0
    [ "$(cd "$OLD" && pwd)" = "$(cd "$BENCH/.." && pwd)" ] && return 0
    local d f n=0
    # only the 1k multiples of NBODY6 and of the older HENDOS (for comparison):
    # nothing whose name a job here uses for something different (a
    # quick_petar run from before the tree-step scan, say)
    for d in "$OLD"/benchmark/results/fractal_mult_1k_s*_nbody6/ \
             "$OLD"/benchmark/results/fractal_mult_1k_s*_hendos/ \
             "$OLD"/benchmark/results/fractal_mult_1k_s*_hendos_tight/; do
        [ -f "$d/results.json" ] || continue
        [ -e "$BENCH/results/$(basename "$d")" ] && continue
        cp -rp "$d" "$BENCH/results/" && n=$((n + 1))
    done
    for f in "$OLD"/run/data/bench_fractal_mult_1k_* "$OLD"/benchmark/results/ics_fractal_mult_1k_*; do
        [ -f "$f" ] || continue
        case $f in */run/data/*) dest="$BENCH/../run/data" ;; *) dest="$BENCH/results" ;; esac
        mkdir -p "$dest"
        [ -e "$dest/$(basename "$f")" ] || cp -p "$f" "$dest/"
    done
    [ $n -gt 0 ] && log "took in $n finished result(s) from $OLD"
    return 0
}

# ---- the jobs, and what has happened to each
if [ -n "$JOBSFILE" ]; then
    mapfile -t JOBS < <(grep -v '^ *#' "$JOBSFILE" | grep -v '^ *$')
else
    mapfile -t JOBS < <(jobs_list)
fi
NJ=${#JOBS[@]}
declare -a STATE START END PID LIMIT
for i in $(seq 0 $((NJ - 1))); do STATE[$i]=waiting; START[$i]=""; END[$i]=""; PID[$i]=""; done
jobname() { read -r a b c d <<< "${JOBS[$1]}"; echo "${a}_t${b}_s${c}"; }
outlist() { echo "$CX/logs/$(jobname "$1").out"; }
# a job is done if every test directory it ran has results.json
isdone() {
    local o="$(outlist "$1")" d
    [ -s "$o" ] || return 1
    while read -r d; do [ -f "$d/results.json" ] || return 1; done < "$o"
    return 0
}

writestatus() {
    local i nw=0 nr=0 nd=0 nf=0 nt=0 ns=0 tmp="$STATUS.tmp"
    for i in $(seq 0 $((NJ - 1))); do
        case ${STATE[$i]} in waiting) nw=$((nw+1));; running) nr=$((nr+1));; done) nd=$((nd+1));;
            failed) nf=$((nf+1));; timeout) nt=$((nt+1));; *) ns=$((ns+1));; esac
    done
    {
        echo "HENDOS Christmas benchmarks - $(date '+%Y-%m-%d %H:%M')   (driver pid $$, $NJOBS at once, $NCORES cores)"
        oldrunning && echo "the old multiples_nbody6 run is still going (one core fewer for this script)"
        echo "jobs: $nd done, $nr running, $nw waiting, $nf failed, $nt timed out, $ns skipped (of $NJ)"
        echo "load: $(cut -d' ' -f1-3 /proc/loadavg 2>/dev/null)   disk free: $(df -h "$BENCH" | awk 'NR==2{print $4}')"
        echo
        printf "%-34s %-9s %-17s %-17s %8s\n" job state started ended hours
        for i in $(seq 0 $((NJ - 1))); do
            local h=""
            if [ -n "${START[$i]}" ]; then
                local e=${END[$i]:-$(date +%s)}
                h=$(awk -v a="${START[$i]}" -v b="$e" 'BEGIN{printf "%.1f", (b-a)/3600}')
            fi
            printf "%-34s %-9s %-17s %-17s %8s\n" "$(jobname "$i")" "${STATE[$i]}" \
                "$([ -n "${START[$i]}" ] && date -d @"${START[$i]}" '+%Y-%m-%d %H:%M')" \
                "$([ -n "${END[$i]}" ] && date -d @"${END[$i]}" '+%Y-%m-%d %H:%M')" "$h"
        done
        echo
        echo "logs: results/christmas/logs/<job>.log; every table: results/summary.txt"
    } > "$tmp" && mv -f "$tmp" "$STATUS"
}

# ---- 0. build, initial conditions, checks
log "christmas.sh started: $NJ jobs, $NJOBS at once, PETAR=$PETAR, NBODY6=$NBODY6, OLD=$OLD"
takeold
SETS=$(for j in "${JOBS[@]}"; do echo "${j%% *}"; done | awk '!seen[$0]++')
declare -A BAD
for set in $SETS; do
    seeds=$(for j in "${JOBS[@]}"; do read -r a b c d <<< "$j"; [ "$a" = "$set" ] && echo "$c"; done | sort -nu | tr '\n' ' ')
    env MAKE=$MAKE ONLY=ics SEEDS="$seeds" ./run_benchmarks.sh "$set" christmas > "$CX/logs/ics_$set.log" 2>&1
    rc=$?
    if [ "$MAKE" = 1 ] && [ $rc = 1 ]; then log "the build failed: see $CX/logs/ics_$set.log and benchmark/build.log"; exit 1; fi
    MAKE=0
    [ $rc = 2 ] && log "$set: some initial conditions could not be made (those seeds are skipped): see logs/ics_$set.log"
done
for set in $SETS; do
    case $set in *hendos*) continue ;; esac            # HENDOS alone: no check
    first=$(for j in "${JOBS[@]}"; do read -r a b c d <<< "$j"; [ "$a" = "$set" ] && { echo "$c"; break; }; done)
    cl="$CX/logs/check_$set.log"
    if env MAKE=0 ONLY=check FORCE=0 SEEDS="$first" ./run_benchmarks.sh "$set" christmas > "$cl" 2>&1; then
        log "$set: check passed"
    elif grep -q '^ *FAIL' "$cl" && ! grep '^ *FAIL' "$cl" | grep -qv -e 'energy error' -e 'agree on the positions'; then
        # it ran, read and wrote correctly, and only its accuracy was outside
        # the check's limits: that is a result, not a fault, so its jobs run
        log "$set: WARNING - check passed except for accuracy ($(grep '^ *FAIL' "$cl" | sed 's/^ *FAIL *//' | tr '\n' ';')); its jobs run"
    else
        BAD[$set]=1
        log "$set: check FAILED (could not run, or wrong units or snapshots) - its jobs are skipped (see logs/check_$set.log)"
    fi
done
for i in $(seq 0 $((NJ - 1))); do
    set=${JOBS[$i]%% *}
    if [ -n "${BAD[$set]:-}" ]; then STATE[$i]=skipped
    elif [ "$TRYTIMEOUTS" != 1 ] && [ -f "$CX/logs/$(jobname "$i").timeout" ]; then STATE[$i]=timeout
    elif isdone "$i"; then STATE[$i]=done
    fi
done
writestatus

# ---- 1. the jobs
launch() {
    local i=$1 set tno seed lim
    read -r set tno seed lim <<< "${JOBS[$i]}"
    : > "$(outlist "$i")"
    setsid nice -n "$NICE" env MAKE=0 CHECK=0 TESTNO="$tno" SEEDS="$seed" OUTLIST="$(outlist "$i")" \
        ./run_benchmarks.sh "$set" christmas > "$CX/logs/$(jobname "$i").log" 2>&1 &
    PID[$i]=$!; START[$i]=$(date +%s); END[$i]=""; STATE[$i]=running
    LIMIT[$i]=$(awk -v h="$lim" 'BEGIN{printf "%d", h * 3600}')
    log "started $(jobname "$i") (pid ${PID[$i]}, limit $lim h)"
}
wasold=0; oldrunning && wasold=1
while :; do
    nrun=0; left=0
    for i in $(seq 0 $((NJ - 1))); do
        [ "${STATE[$i]}" = running ] || continue
        if kill -0 "${PID[$i]}" 2>/dev/null; then
            if [ $(( $(date +%s) - START[$i] )) -gt "${LIMIT[$i]}" ]; then
                kill -TERM -- "-${PID[$i]}" 2>/dev/null; sleep 30; kill -KILL -- "-${PID[$i]}" 2>/dev/null
                wait "${PID[$i]}" 2>/dev/null
                STATE[$i]=timeout; END[$i]=$(date +%s); touch "$CX/logs/$(jobname "$i").timeout"
                log "KILLED $(jobname "$i"): longer than its limit"
            else
                nrun=$((nrun + 1))
            fi
        else
            wait "${PID[$i]}" 2>/dev/null
            END[$i]=$(date +%s)
            if isdone "$i"; then STATE[$i]=done; log "finished $(jobname "$i")"
            else STATE[$i]=failed; log "FAILED $(jobname "$i") - see logs/$(jobname "$i").log"; fi
        fi
    done
    # the old NBODY6 run has just finished: take in its results
    if [ $wasold = 1 ] && ! oldrunning; then
        # (a seed it finished is here now, so its job here ends at once)
        wasold=0; takeold; log "the old multiples_nbody6 run has finished"
    fi
    slots=$NJOBS; oldrunning && slots=$((NJOBS - 1))
    for i in $(seq 0 $((NJ - 1))); do
        [ "${STATE[$i]}" = waiting ] || continue
        left=$((left + 1))
        [ $nrun -lt $slots ] || continue
        [ "${JOBS[$i]%% *}" = multiples_nbody6 ] && oldrunning && continue
        launch "$i"; nrun=$((nrun + 1)); left=$((left - 1))
    done
    writestatus
    [ $nrun = 0 ] && [ $left = 0 ] && break
    sleep "$POLL"
done
log "all jobs finished or given up; see $STATUS and results/summary.txt"
