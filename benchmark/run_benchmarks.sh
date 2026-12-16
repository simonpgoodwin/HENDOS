#!/bin/bash
# =====================================================================
# HENDOS against PeTar or Starlab's kira: the whole benchmark in one go
#
#   cd HENDOS/benchmark
#   ./run_benchmarks.sh            the standard set (a few hours: three seeds)
#   ./run_benchmarks.sh quick      one small test, to try things out (minutes)
#   ./run_benchmarks.sh quick_petar  the same, HENDOS against PeTar (PETAR=path)
#   ./run_benchmarks.sh quick_nbody6 the same, HENDOS against NBODY6 (NBODY6=path
#                                  to a copy patched by nbody6_patch.py)
#   ./run_benchmarks.sh scan_nbody6  NBODY6 alone on one sphere, one setting
#                                  changed at a time: what sets its energy floor
#   ./run_benchmarks.sh etar_nbody6  NBODY6 with ETAR = ETAI/2, /4, /8 (seeds 1-3)
#   ./run_benchmarks.sh floor_nbody6 NBODY6's KS settings, one at a time (seeds 1-3)
#   ./run_benchmarks.sh mscan_nbody6 NBODY6 on the multiples (seed 1, 0.125 Myr),
#                                  one setting at a time
#   ./run_benchmarks.sh big        the standard set plus 16,000 stars (many hours)
#   ./run_benchmarks.sh check      only build, make the stars and run the check
#   ./run_benchmarks.sh multiples_hendos  the same with HENDOS alone (eta 0.02,
#                                  then 0.01): a convergence ensemble
#   ./run_benchmarks.sh multiples_petar   the same with PeTar (PETAR=path): HENDOS's
#                                  runs come from multiples_hendos, PeTar's here
#   ./run_benchmarks.sh multiples_nbody6  the same with NBODY6 (NBODY6=path)
#   ./run_benchmarks.sh multiples_hendos_gg  multiples_hendos with GGMERGE (14 Dec)
#   ./run_benchmarks.sh mult2k_hendos | mult2k_petar | mult4k_hendos | mult4k_petar
#                                  the multiples cluster with 2 and 4 times the systems
#   ./run_benchmarks.sh long_hendos  the 1k multiples to 10 Myr (HENDOS)
#   ./christmas.sh                 runs the outstanding sets, several at once, for a
#                                  fortnight unattended (see christmas.sh)
#   ./run_benchmarks.sh multiples  cool fractals with primordial binaries and
#                                  triples, an ensemble of 20 (see README.md;
#                                  a few days on one core). Each member is
#                                  finished before the next is started, so
#                                  stopping it part way leaves a smaller ensemble
#
# What it does:
#   1. builds hermite and makeics (make in ../run)
#   2. makes the initial conditions of every test (files in benchmark/ics)
#   3. runs  bench.py --check  on the first of them: kira and HENDOS
#      are run for one output interval and the results compared. If that
#      fails the script stops, as nothing after it would mean anything.
#   4. runs bench.py for every test, one directory each in
#      benchmark/results/<test>_s<seed>, then puts all the tables in
#      benchmark/results/summary.txt
#
# Settings, given in front of the command, e.g.
#   KIRA=/opt/starlab/bin/kira SEEDS="1 2 3" ./run_benchmarks.sh
#   KIRA      the kira executable                      [kira, on your path]
#   PETAR     the PeTar executable (multiples_petar)   [petar, on your path]
#   NBODY6    the NBODY6 executable, from a copy patched by nbody6_patch.py
#             (quick_nbody6, multiples_nbody6)         [nbody6, on your path]
#   SEEDS     random number seeds: every test is run once for each
#             (single runs vary, so use several for anything you quote)
#                                                      ["1 2 3"]
#   THREADS   OpenMP threads for HENDOS. 1 is the fair comparison with
#             kira, which is serial                    [1]
#   MAKE      0 = use the executables already in ../run, do not run make
#                                                      [1]
#   FORCE     1 = carry on even if the check fails     [0]
#   REDO      1 = run again tests already finished     [0]
#   ONLY      ics: only make the initial conditions; check: stop after the check
#   CHECK     0 = skip the check                       [1]
#   TESTNO    n = run only the n-th test of the set (these three are for christmas.sh)
#
# THE TESTS (the table below; times in Myr). Change them here.
#   name             tend  HENDOS modes             what it tests
#   plummer_eq_1k     10   direct neighbours        the basic integrators
#   plummer_imf_1k    10   direct neighbours        the same with a mass spectrum
#   fractal_cool_1k    5   direct neighbours nofew nobin   binaries and multiples forming
#   plummer_eq_4k      4   direct neighbours        where the neighbour scheme pays
#   plummer_eq_16k     1   direct neighbours tree   (big only) large N, and the tree
#   fractal_mult_1k    5   direct                   (multiples) primordial binaries and
#                                                   triples in a collapsing cool fractal
# A test whose name contains "mult" is made in two steps: makeics makes the
# systems, then addmultiples.py makes binaries and triples of them.
# Anything after a | on a test's line is passed on to bench.py.
# Each runs to a few crossing times; the energy errors are measured in the
# same way for both codes from the snapshots (see README.md).
# =====================================================================
set -u
cd "$(dirname "$0")"
BENCH=$(pwd)
RUN=$(cd ../run && pwd)
KIRA=${KIRA:-kira}
PETAR=${PETAR:-petar}
NBODY6=${NBODY6:-nbody6}
SET=${1:-standard}
NOKIRA=0; DOCHECK=1
OTHER=kira                                     # the code HENDOS is compared with
[[ $SET == *petar ]] && { OTHER=PeTar; NOKIRA=1; }
[[ $SET == *nbody6 ]] && { OTHER=NBODY6; NOKIRA=1; }
[[ $SET == *hendos* ]] && { OTHER="itself (no other code)"; NOKIRA=1; DOCHECK=0; }
case $SET in
    multiples*)  SEEDS=${SEEDS:-"$(seq -s ' ' 1 20)"} ;;
    mult2k*|long_hendos) SEEDS=${SEEDS:-"$(seq -s ' ' 1 10)"} ;;
    mult4k*)     SEEDS=${SEEDS:-"1 2 3 4 5"} ;;
    *)           SEEDS=${SEEDS:-"1 2 3"} ;;
esac
THREADS=${THREADS:-1}
MAKE=${MAKE:-1}
FORCE=${FORCE:-0}
REDO=${REDO:-0}       # 1: run again tests that have already finished
ICTRIES=${ICTRIES:-5} # tries at making a test's initial conditions (makeics seed + 1000 each)
ONLY=${ONLY:-}        # ics: stop after making the initial conditions; check: after the check
CHECK=${CHECK:-1}     # 0: skip the check (christmas.sh does it once, before its jobs)
TESTNO=${TESTNO:-}    # n: run only the n-th test of the set (christmas.sh)
[ "$CHECK" = 0 ] && DOCHECK=0

# >>> CHANGE HERE: the tests - name, tend (Myr), HENDOS modes
QUICK=(  "plummer_eq_1k   2  direct neighbours" )
# quick_petar: the same Plummer spheres, HENDOS against PeTar (minutes)
QUICKP=( "plummer_eq_1k:petar   2  direct neighbours | --skip-kira --petar $PETAR --petar-dtsoft auto auto/4 auto/16" )
STANDARD=( "plummer_eq_1k  10  direct neighbours"
           "plummer_imf_1k 10  direct neighbours"
           "fractal_cool_1k 5  direct neighbours nofew nobin"
           "plummer_eq_4k   4  direct neighbours" )
BIG=(      "plummer_eq_16k  1  direct neighbours tree" )
# multiples: pass 1 is the ensemble (one run of each code per member, every
# member); pass 2, only once pass 1 is finished, the same members at smaller
# eta, to check convergence. A name:tag runs the test 'name' into results/name_s<seed>_tag.
# multiples_hendos: the same members with HENDOS alone (kira cannot do this
# problem: 4% of the cluster's energy lost in 0.125 Myr, and 50 times
# HENDOS's time - see README.md), a convergence ensemble, eta 0.02 then 0.01
MULTH=(    "fractal_mult_1k:hendos        5  direct | --skip-kira --eta-hendos 0.02 --nout 40"
           "fractal_mult_1k:hendos_tight  5  direct | --skip-kira --eta-hendos 0.01 --nout 40" )
# multiples_petar: the same members with PeTar (PETAR=/path/to/petar), first
# with the tree step PeTar chooses itself, then a quarter of it (and its AR
# integrator tighter, 1e-10), into results/fractal_mult_1k_s<seed>_petar and
# _petar_tight. PeTar's accuracy is set by its tree step (see bench.py).
MULTP=(    "fractal_mult_1k:petar        5  direct | --skip-kira --skip-hendos --petar $PETAR --petar-dtsoft auto --nout 40"
           "fractal_mult_1k:petar_tight  5  direct | --skip-kira --skip-hendos --petar $PETAR --petar-dtsoft auto/4 --petar-ar-err 1e-10 --nout 40" )
# quick_nbody6 and multiples_nbody6: the same against NBODY6 (NBODY6=path),
# ETAI as listed (ETAR = ETAI, ETAU 0.2), into results/<name>_s<seed>_nbody6
QUICKN=( "plummer_eq_1k:nbody6  2  direct neighbours | --skip-kira --nbody6 $NBODY6 --eta-nbody6 0.04 0.02 0.01" )
# scan_nbody6: what sets NBODY6's energy floor (about 1e-6 at standard
# settings, 10 Dec): one 1k Plummer sphere, ETAI 0.01, one thing changed at
# a time (HENDOS is run only in the check)
SCANN=( "plummer_eq_1k:n6_base     2  direct | --skip-kira --skip-hendos --nbody6 $NBODY6 --eta-nbody6 0.01 0.005"
        "plummer_eq_1k:n6_etar     2  direct | --skip-kira --skip-hendos --nbody6 $NBODY6 --eta-nbody6 0.01 --nbody6-etar 0.5"
        "plummer_eq_1k:n6_etau     2  direct | --skip-kira --skip-hendos --nbody6 $NBODY6 --eta-nbody6 0.01 --nbody6-etau 0.05"
        "plummer_eq_1k:n6_noslow   2  direct | --skip-kira --skip-hendos --nbody6 $NBODY6 --eta-nbody6 0.01 --nbody6-kz 26=0"
        "plummer_eq_1k:n6_nocorr   2  direct | --skip-kira --skip-hendos --nbody6 $NBODY6 --eta-nbody6 0.01 --nbody6-kz 38=0"
        "plummer_eq_1k:n6_nb200    2  direct | --skip-kira --skip-hendos --nbody6 $NBODY6 --eta-nbody6 0.01 --nbody6-nnbmax 200 --nbody6-kz 40=0"
        "plummer_eq_1k:n6_nb640    2  direct | --skip-kira --skip-hendos --nbody6 $NBODY6 --eta-nbody6 0.01 --nbody6-nnbmax 640 --nbody6-kz 40=0" )
# etar_nbody6: ETAR is what sets NBODY6's floor (scan_nbody6, 10 Dec: ETAR
# halved took 1.4e-6 to 1e-7; ETAU, slow-down, KZ(38) did nothing): ETAI
# 0.02, 0.01, 0.005 with ETAR = ETAI/2, /4, /8, on the quick spheres
ETARN=( "plummer_eq_1k:n6_r2  2  direct | --skip-kira --skip-hendos --nbody6 $NBODY6 --eta-nbody6 0.02 0.01 0.005 --nbody6-etar 0.5"
        "plummer_eq_1k:n6_r4  2  direct | --skip-kira --skip-hendos --nbody6 $NBODY6 --eta-nbody6 0.02 0.01 0.005 --nbody6-etar 0.25"
        "plummer_eq_1k:n6_r8  2  direct | --skip-kira --skip-hendos --nbody6 $NBODY6 --eta-nbody6 0.02 0.01 0.005 --nbody6-etar 0.125" )
# floor_nbody6: with ETAR small NBODY6 still stops at 1e-7 to 1e-6 (etar_nbody6,
# 10 Dec), worst on seed 3, which has the most close pairs. At ETAI 0.01,
# ETAR 0.0025, one KS-side setting changed at a time
FLOORN=( "plummer_eq_1k:n6f_base    2  direct | --skip-kira --skip-hendos --nbody6 $NBODY6 --eta-nbody6 0.01 --nbody6-etar 0.25"
         "plummer_eq_1k:n6f_etau    2  direct | --skip-kira --skip-hendos --nbody6 $NBODY6 --eta-nbody6 0.01 --nbody6-etar 0.25 --nbody6-etau 0.05"
         "plummer_eq_1k:n6f_noslow  2  direct | --skip-kira --skip-hendos --nbody6 $NBODY6 --eta-nbody6 0.01 --nbody6-etar 0.25 --nbody6-kz 26=0"
         "plummer_eq_1k:n6f_gmin    2  direct | --skip-kira --skip-hendos --nbody6 $NBODY6 --eta-nbody6 0.01 --nbody6-etar 0.25 --nbody6-gmin 1e-9"
         "plummer_eq_1k:n6f_all     2  direct | --skip-kira --skip-hendos --nbody6 $NBODY6 --eta-nbody6 0.01 --nbody6-etar 0.25 --nbody6-etau 0.05 --nbody6-kz 26=0 --nbody6-gmin 1e-9"
         "plummer_eq_1k:n6f_nb200   2  direct | --skip-kira --skip-hendos --nbody6 $NBODY6 --eta-nbody6 0.01 --nbody6-etar 0.25 --nbody6-nnbmax 200 --nbody6-kz 40=0" )
# mscan_nbody6: on the multiples NBODY6 lost 1.8e-4 of the total energy (4e-3
# of the cluster's own) in its first 0.125 Myr, and its own check agrees
# (11 Dec). Seed 1, 0.125 Myr, one setting changed at a time (ETAI 0.01)
MSCANN=( "fractal_mult_1k:n6m_base    0.125  direct | --skip-kira --skip-hendos --nbody6 $NBODY6 --eta-nbody6 0.01 --nout 2"
         "fractal_mult_1k:n6m_eta     0.125  direct | --skip-kira --skip-hendos --nbody6 $NBODY6 --eta-nbody6 0.005 0.0025 --nout 2"
         "fractal_mult_1k:n6m_etau    0.125  direct | --skip-kira --skip-hendos --nbody6 $NBODY6 --eta-nbody6 0.01 --nout 2 --nbody6-etau 0.05"
         "fractal_mult_1k:n6m_noslow  0.125  direct | --skip-kira --skip-hendos --nbody6 $NBODY6 --eta-nbody6 0.01 --nout 2 --nbody6-kz 26=0"
         "fractal_mult_1k:n6m_gmin6   0.125  direct | --skip-kira --skip-hendos --nbody6 $NBODY6 --eta-nbody6 0.01 --nout 2 --nbody6-gmin 1e-6"
         "fractal_mult_1k:n6m_nomult  0.125  direct | --skip-kira --skip-hendos --nbody6 $NBODY6 --eta-nbody6 0.01 --nout 2 --nbody6-kz 15=0"
         "fractal_mult_1k:n6m_all     0.125  direct | --skip-kira --skip-hendos --nbody6 $NBODY6 --eta-nbody6 0.005 --nout 2 --nbody6-etau 0.05 --nbody6-kz 26=0" )
# ETAI 0.01 and 0.0025 (mscan_nbody6, 11 Dec: 4e-3 and 2e-4 of the cluster's
# energy in 0.125 Myr; ETAR = ETAI/2, ETAU 0.2, slow-down on and GMIN 1e-9 were
# the best of the settings tried)
MULTN=(    "fractal_mult_1k:nbody6  5  direct | --skip-kira --skip-hendos --nbody6 $NBODY6 --eta-nbody6 0.01 0.0025 --nout 40" )
# multiples_hendos_gg: multiples_hendos again with GGMERGE (95e61d3, 14 Dec), into
# new directories so that the runs of the older code are kept for comparison
MULTHG=(   "fractal_mult_1k:hendos_gg        5  direct | --skip-kira --eta-hendos 0.02 --nout 40"
           "fractal_mult_1k:hendos_gg_tight  5  direct | --skip-kira --eta-hendos 0.01 --nout 40" )
# mult2k_* and mult4k_*: the multiples cluster with twice and four times as many
# systems (same radius, so denser), HENDOS with neighbours, PeTar with its own
# tree step; long_hendos: the 1k multiples to 10 Myr (all for christmas.sh)
M2H=(      "fractal_mult_2k:hendos  5  neighbours | --skip-kira --eta-hendos 0.02 --nout 40" )
M2P=(      "fractal_mult_2k:petar   5  direct | --skip-kira --skip-hendos --petar $PETAR --petar-dtsoft auto --nout 40" )
M4H=(      "fractal_mult_4k:hendos  5  neighbours | --skip-kira --eta-hendos 0.02 --nout 40" )
M4P=(      "fractal_mult_4k:petar   5  direct | --skip-kira --skip-hendos --petar $PETAR --petar-dtsoft auto --nout 40" )
LONGH=(    "fractal_mult_1k:hendos_gg_10myr  10  direct | --skip-kira --eta-hendos 0.02 --nout 80" )
MULT=(     "fractal_mult_1k        5  direct | --eta-hendos 0.02 --eta-kira 0.1 --nout 40"
           "fractal_mult_1k:tight  5  direct | --eta-hendos 0.01 --eta-kira 0.05 --nout 40" )

case "$SET" in
    quick)    TESTS=("${QUICK[@]}") ;;
    quick_petar) TESTS=("${QUICKP[@]}") ;;
    standard) TESTS=("${STANDARD[@]}") ;;
    big)      TESTS=("${STANDARD[@]}" "${BIG[@]}") ;;
    check)    TESTS=("${QUICK[@]}") ;;
    multiples) TESTS=("${MULT[@]}") ;;
    multiples_hendos) TESTS=("${MULTH[@]}") ;;
    multiples_petar) TESTS=("${MULTP[@]}") ;;
    quick_nbody6) TESTS=("${QUICKN[@]}") ;;
    scan_nbody6) TESTS=("${SCANN[@]}"); SEEDS="1" ;;
    etar_nbody6) TESTS=("${ETARN[@]}") ;;
    floor_nbody6) TESTS=("${FLOORN[@]}") ;;
    mscan_nbody6) TESTS=("${MSCANN[@]}"); SEEDS="1" ;;
    multiples_nbody6) TESTS=("${MULTN[@]}") ;;
    multiples_hendos_gg) TESTS=("${MULTHG[@]}") ;;
    mult2k_hendos) TESTS=("${M2H[@]}") ;;
    mult2k_petar)  TESTS=("${M2P[@]}") ;;
    mult4k_hendos) TESTS=("${M4H[@]}") ;;
    mult4k_petar)  TESTS=("${M4P[@]}") ;;
    long_hendos)   TESTS=("${LONGH[@]}") ;;
    *) echo "usage: $0 [quick|quick_petar|quick_nbody6|scan_nbody6|etar_nbody6|floor_nbody6|mscan_nbody6|standard|big|check|multiples|multiples_hendos|multiples_hendos_gg|multiples_petar|multiples_nbody6|mult2k_hendos|mult2k_petar|mult4k_hendos|mult4k_petar|long_hendos]"; exit 1 ;;
esac
if [ -n "$TESTNO" ]; then
    [ "$TESTNO" -ge 1 ] && [ "$TESTNO" -le ${#TESTS[@]} ] || { echo "ERROR: TESTNO=$TESTNO, but '$SET' has ${#TESTS[@]} test(s)"; exit 1; }
    TESTS=("${TESTS[$((TESTNO - 1))]}")
fi

echo "=============================================================================="
echo "  HENDOS against $OTHER: '$SET' set, seeds $SEEDS, HENDOS on $THREADS thread(s)"
echo "=============================================================================="

# ---- 1. build
if [ "$MAKE" = 1 ]; then
    echo "building hermite and makeics ..."
    if ! make -C "$RUN" hermite makeics > "$BENCH/build.log" 2>&1; then
        echo "ERROR: the build failed - see benchmark/build.log"
        echo "       (hermite needs a C compiler with OpenMP, makeics gfortran)"
        exit 1
    fi
fi
for exe in hermite makeics; do
    [ -x "$RUN/$exe" ] || { echo "ERROR: no $RUN/$exe"; exit 1; }
done
if [ $NOKIRA = 0 ] && ! command -v "$KIRA" > /dev/null 2>&1 && [ ! -x "$KIRA" ]; then
    echo "ERROR: cannot find kira ('$KIRA'). Put it on your path or give KIRA=/path/to/kira"
    exit 1
fi

# ---- 2. initial conditions: one file per test and seed
mkdir -p "$RUN/data" "$BENCH/results"
icname() { echo "data/bench_$1_s$2.dat"; }
FAILED=()
for t in "${TESTS[@]}"; do
    read -r name tend modes <<< "${t%%|*}"
    name=${name%%:*}
    for seed in $SEEDS; do
        ic=$(icname "$name" "$seed")
        [ -f "$RUN/$ic" ] && continue
        mk=$ic
        [[ $name == *mult* ]] && mk=${ic%.dat}_sys.dat         # makeics makes the systems
        log="$BENCH/results/ics_${name}_s$seed.log"
        : > "$log"
        # A fractal fails for about one seed in ten at fdim 1.6 (too few stars
        # left in the sphere - see FRACTAL_README.md). Then makeics is tried
        # again with its seed + 1000, + 2000, ... (up to ICTRIES times); the
        # seed used is in the log and in results/ics_<name>_s<seed>.seed.
        # Every code reads the same file, so they all get the same stars.
        # addmultiples.py always uses the test's own seed.
        for try in $(seq 0 $((ICTRIES - 1))); do
            gseed=$((seed + 1000 * try))
            rm -f "$RUN/$mk" "$RUN/$ic"
            sed -e "s|^\( *seed *=\).*|\1 $gseed|" -e "s|^\( *outfile *=\).*|\1 '$mk'|" \
                "$BENCH/ics/$name.nml" > "$BENCH/results/ics_${name}_s$seed.nml"
            echo "=== makeics with seed $gseed" >> "$log"
            (cd "$RUN" && ./makeics "$BENCH/results/ics_${name}_s$seed.nml" >> "$log" 2>&1)
            [ -f "$RUN/$mk" ] || continue
            if [[ $name == *mult* ]]; then
                (cd "$RUN" && python3 "$BENCH/addmultiples.py" "$mk" "$ic" --seed "$seed" \
                    >> "$log" 2>&1) || rm -f "$RUN/$ic"
            fi
            [ -f "$RUN/$ic" ] && break
        done
        if [ ! -f "$RUN/$ic" ]; then
            echo "  ** could not make $ic in $ICTRIES tries - see results/ics_${name}_s$seed.log; test skipped"
            FAILED+=("${name}_s$seed")
        else
            echo "$gseed" > "$BENCH/results/ics_${name}_s$seed.seed"
            if [ "$gseed" = "$seed" ]; then
                echo "  made $ic"
            else
                echo "  made $ic (makeics seed $gseed: seed $seed left too few stars in the sphere)"
            fi
        fi
    done
done

if [ "$ONLY" = ics ]; then
    [ ${#FAILED[@]} = 0 ] && exit 0
    echo "  initial conditions that could not be made: ${FAILED[*]}"; exit 2
fi

if [[ $SET == *petar ]] && ! command -v "$PETAR" > /dev/null 2>&1 && [ ! -x "$PETAR" ]; then
    echo "ERROR: cannot find PeTar: PETAR is '$PETAR'."
    if [ -L "$PETAR" ]; then
        echo "       It is a link to '$(readlink "$PETAR")', which does not exist - PeTar"
        echo "       was probably moved after it was installed (reinstall it where it is now)."
    elif [ -e "$PETAR" ]; then
        echo "       It exists but cannot be run (chmod +x?)."
    else
        echo "       Nothing is there. Give the full path: PETAR=/path/to/petar/bin/petar"
        echo "       (tcsh: env PETAR=/path/to/petar/bin/petar ./run_benchmarks.sh ...)"
    fi
    exit 1
fi

if [[ $SET == *nbody6 ]] && ! command -v "$NBODY6" > /dev/null 2>&1 && [ ! -x "$NBODY6" ]; then
    echo "ERROR: cannot find NBODY6: NBODY6 is '$NBODY6'. Give the full path to the"
    echo "       copy patched by nbody6_patch.py, e.g."
    echo "       (tcsh) env NBODY6=/path/to/nbody6_bench/Ncode/nbody6 ./run_benchmarks.sh $SET"
    exit 1
fi

# ---- 3. the check (kira or PeTar against HENDOS; not for the HENDOS-only set)
if [ $DOCHECK = 1 ]; then
read -r name tend modes <<< "${TESTS[0]%%|*}"
name=${name%%:*}
extra=""
[[ ${TESTS[0]} == *"|"* ]] && extra=${TESTS[0]#*|}
seed=${SEEDS%% *}
echo
echo "checking $OTHER and HENDOS on $(icname "$name" "$seed") ..."
(cd "$RUN" && python3 "$BENCH/bench.py" "$(icname "$name" "$seed")" --tend "$tend" \
    --kira "$KIRA" --threads "$THREADS" --out "$BENCH/results/check_$SET" --check $extra)
ok=$?
if [ $ok != 0 ] && [ "$FORCE" != 1 ]; then
    echo "The check failed: stopping. Look at the logs in benchmark/results/check_$SET"
    echo "(FORCE=1 carries on regardless)."
    exit 1
fi
[ "$SET" = check ] && exit $ok
fi
[ "$ONLY" = check ] && exit 0

# ---- 4. the benchmarks
write_summary() {
    summary="$BENCH/results/summary.txt"
    tmp="$summary.tmp.$$"
    {
        if [ -n "${OUTLIST:-}" ]; then
            echo "HENDOS benchmarks (christmas.sh): every finished test, whichever set; last written by '$SET'"
        else
            echo "HENDOS against $OTHER - '$SET' set, seeds $SEEDS, HENDOS on $THREADS thread(s)"
        fi
        case $SET in
            *nbody6)          echo "NBODY6: $(command -v "$NBODY6" || echo "$NBODY6")    date: $(date '+%Y-%m-%d %H:%M')" ;;
            *petar)           echo "PeTar: $(command -v "$PETAR" || echo "$PETAR")    date: $(date '+%Y-%m-%d %H:%M')" ;;
            multiples_hendos) echo "date: $(date '+%Y-%m-%d %H:%M')" ;;
            *)                echo "kira: $(command -v "$KIRA" || echo "$KIRA")    date: $(date '+%Y-%m-%d %H:%M')" ;;
        esac
        for d in "$BENCH"/results/*_s*/; do
            [ -f "$d/results.txt" ] && { echo; cat "$d/results.txt"; }
        done
    } > "$tmp" && mv -f "$tmp" "$summary"     # whole, even with several runs at once
}
for t in "${TESTS[@]}"; do
    read -r name tend modes <<< "${t%%|*}"
    tag=""
    [[ $name == *:* ]] && tag=_${name#*:}
    name=${name%%:*}
    extra=""
    [[ $t == *"|"* ]] && extra=${t#*|}
    for seed in $SEEDS; do
        [[ " ${FAILED[*]-} " == *" ${name}_s$seed "* ]] && continue
        out="$BENCH/results/${name}_s$seed$tag"
        [ -n "${OUTLIST:-}" ] && echo "$out" >> "$OUTLIST"     # (christmas.sh)
        # a test already finished (results.json there) is not run again, so
        # the script can be stopped and started again where it left off
        if [ "$REDO" != 1 ] && [ -f "$out/results.json" ]; then
            echo "  ${name}_s$seed$tag finished already (REDO=1 to run it again)"; continue
        fi
        echo
        echo "------------------------------------------------------------------------------"
        echo "  $name, seed $seed, to $tend Myr, HENDOS modes: $modes"
        echo "------------------------------------------------------------------------------"
        (cd "$RUN" && python3 "$BENCH/bench.py" "$(icname "$name" "$seed")" \
            --tend "$tend" --modes $modes --kira "$KIRA" --threads "$THREADS" --out "$out" $extra)
        write_summary                       # after every member, so it is always up to date
    done
done

# ---- summary: every table in one file
write_summary
echo
echo "Done. All the tables are in benchmark/results/summary.txt, and each test's"
echo "plots (bench_time_error.png, bench_halfmass.png) are in its own directory there."
