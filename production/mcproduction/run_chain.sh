#!/bin/bash
# Produce one MiniAOD and one NanoAOD file from a gridpack.
# Runs on a batch node (through submit.sh) or directly on lxplus for a test.
MCPROD_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
source "$MCPROD_DIR/lib.sh"

usage() {
    cat <<U
Usage: $0 -g GRIDPACK -c CAMPAIGN -o OUTPUT [options]
  -g, --gridpack FILE      gridpack (davs://, root:// or a path)
  -c, --campaign NAME      one of: $(cd "$MCPROD_DIR/campaigns" && ls | sed 's/\.sh$//' | tr '\n' ' ')
  -o, --output FOLDER      output folder (davs://, root:// or a path)
  -n, --events N           events to generate (default 100)
  -j, --job N              number in the output file names (default 0)
      --seed N             first of the 10 random seeds of this job. submit.sh takes it
                           from the seed log. The default is a seed for tests, which
                           depends on the job number.
      --threads N          number of threads, at most 10 (default 1)
      --workdir DIR        where to run (default: current folder)
      --keep               keep the intermediate files
Options to reproduce or test events:
      --process-events N   run only the first N generated events through the later steps
      --pileup-files LIST  use these pileup files, separated by commas
      --legacy-seeds       seeds of the 2025 Run 2 production (only to reproduce it)
      --stop-after STEP    stop after this step
U
    exit "${1:-1}"
}

GRIDPACK= CAMPAIGN= OUTPUT= EVENTS=100 JOB=0 SEED= THREADS=1 WORKDIR=$PWD KEEP=false
PROCESS_EVENTS= PILEUP_FILES= LEGACY_SEEDS=false STOP_AFTER=
while [ $# -gt 0 ]; do
    case $1 in
        -g|--gridpack) GRIDPACK=$2; shift 2 ;;
        -c|--campaign) CAMPAIGN=$2; shift 2 ;;
        -o|--output) OUTPUT=${2%/}; shift 2 ;;
        -n|--events) EVENTS=$2; shift 2 ;;
        -j|--job) JOB=$2; shift 2 ;;
        --seed) SEED=$2; shift 2 ;;
        --threads) THREADS=$2; shift 2 ;;
        --workdir) WORKDIR=$2; shift 2 ;;
        --keep) KEEP=true; shift ;;
        --process-events) PROCESS_EVENTS=$2; shift 2 ;;
        --pileup-files) PILEUP_FILES=$2; shift 2 ;;
        --legacy-seeds) LEGACY_SEEDS=true; shift ;;
        --stop-after) STOP_AFTER=$2; shift 2 ;;
        -h|--help) usage 0 ;;
        *) echo "Unknown option $1"; usage ;;
    esac
done
[ -n "$GRIDPACK" ] && [ -n "$CAMPAIGN" ] && [ -n "$OUTPUT" ] || usage
source "$MCPROD_DIR/config.sh"
load_campaign "$MCPROD_DIR/campaigns/$CAMPAIGN.sh"

# Two jobs that use the same gridpack and the same seed make the same events.
# Every job owns 10 seeds and 100 luminosity blocks of 100 events.
[ "$EVENTS" -le 10000 ] || die "at most 10000 events per job"
[ "$THREADS" -le "$SEEDS_PER_JOB" ] || die "at most $SEEDS_PER_JOB threads per job"
[[ $JOB =~ ^(0|[1-9][0-9]*)$ ]] || die "the job number is not valid: $JOB"
if [ "$LEGACY_SEEDS" = true ]; then
    [ "$THREADS" = 1 ] || die "--legacy-seeds needs one thread"
    [ -z "$SEED" ] || die "use --seed or --legacy-seeds, not both"
    SEED=$(( JOB + 99 )); FIRST_LUMI=$SEED
else
    if [ -z "$SEED" ]; then
        SEED=$(( (JOB + 1) * SEEDS_PER_JOB ))
        [ "$SEED" -lt "$FIRST_LOGGED_SEED" ] || die "tests need a job number below $(( FIRST_LOGGED_SEED / SEEDS_PER_JOB - 1 ))"
        echo "this is a test: its seeds are not in the seed log, so do not use these events in an analysis"
    fi
    [[ $SEED =~ ^[1-9][0-9]*0$ ]] && [ "$SEED" -lt "$MAX_SEED" ] || die "the seed has to be a multiple of 10 between 10 and $MAX_SEED"
    FIRST_LUMI=$(( SEED * 10 ))
fi

mkdir -p "$WORKDIR" && cd "$WORKDIR" || die "cannot use $WORKDIR"
WORKDIR=$PWD
mkdir -p logs
echo "job $JOB: $CAMPAIGN, $EVENTS events, $THREADS thread(s), seed $SEED, on $(hostname)"

DEFAULT_PROXY=/tmp/x509up_u$(id -u)
if [ -z "$X509_USER_PROXY" ]; then
    for p in "$DEFAULT_PROXY" "$JOB_PROXY"; do
        if [ -r "$p" ]; then export X509_USER_PROXY=$p; break; fi
    done
fi

copy_file "$GRIDPACK" "$WORKDIR/gridpack.tar.xz" || die "cannot copy the gridpack"
tar -tJf gridpack.tar.xz > logs/gridpack_contents.txt || die "the gridpack is not readable"
# A 13 TeV gridpack must not be used for a 13.6 TeV campaign, or the other way around
EBEAM=$(tar -xJOf gridpack.tar.xz --wildcards '*InputCards/*run_card.dat' | awk '$3 == "ebeam1" { printf "%d", $1 }')
[ "$(( 2 * ${EBEAM:-0} ))" = "$ECM" ] || die "the gridpack has beams of ${EBEAM:-unknown} GeV, but $CAMPAIGN needs $(( ECM / 2 )) GeV"
HAS_REWEIGHTING=false
if grep -q 'InputCards/.*reweight_card.dat' logs/gridpack_contents.txt; then
    HAS_REWEIGHTING=true
    # Only these gridpacks need the patched NanoAOD release
    [ -s "$NANO_RELEASE_DIR/${STEP_RELEASE[NANO]}.tar.gz" ] \
        || die "the gridpack has reweighting: run ./build_nano_release.sh ${STEP_RELEASE[NANO]} first (see README.md)"
fi

if [ -z "$PILEUP_FILES" ]; then
    LIST=$PILEUP_DIR/$CAMPAIGN.txt
    [ -s "$LIST" ] || die "no pileup list $LIST, run make_pileup_list.sh $CAMPAIGN"
    # Different files for every job, but the same ones if the job is repeated
    PILEUP_FILES=$(shuf -n 5 --random-source=<(seeded_stream "$SEED") "$LIST" | paste -sd,)
    [ -n "$PILEUP_FILES" ] || die "cannot choose pileup files"
fi
echo "gridpack:     $GRIDPACK (reweighting: $HAS_REWEIGHTING)"
echo "pileup files: $PILEUP_FILES"

for v in MCPROD_DIR NANO_RELEASE_DIR WORKDIR GRIDPACK OUTPUT JOB CAMPAIGN EVENTS PROCESS_EVENTS THREADS SEED FIRST_LUMI LEGACY_SEEDS HAS_REWEIGHTING PILEUP_FILES; do
    printf '%s=%q\n' "$v" "${!v}"
done > job.env

INPUT=none
for STEP in "${STEPS[@]}"; do
    START=$SECONDS
    if ! in_container "${STEP_OS[$STEP]}" bash "$MCPROD_DIR/run_step.sh" "$STEP" "$INPUT" > "logs/$STEP.log" 2>&1; then
        echo "---- last lines of logs/$STEP.log"; tail -n 60 "logs/$STEP.log"
        die "step $STEP failed"
    fi
    echo "$STEP done in $(( SECONDS - START )) s"
    if [ "$STEP" = NANO ]; then grep "weights per event" logs/NANO.log; fi
    if [ "$KEEP" != true ]; then
        case $INPUT in
            GEN.root|SIM.root|DIGI.root|HLT.root|RECO.root) rm -f -- "./${INPUT:?}" ;;
        esac
    fi
    INPUT=$STEP.root
    if [ "$STEP" = "$STOP_AFTER" ]; then echo "stopped after $STEP"; exit 0; fi
done

tar -czf logs.tar.gz logs job.env ./*_cfg.py
copy_file "$WORKDIR/MINI.root" "$OUTPUT/MINIAOD/output_$JOB.root" || die "cannot store MiniAOD"
copy_file "$WORKDIR/NANO.root" "$OUTPUT/NANOAOD/output_$JOB.root" || die "cannot store NanoAOD"
copy_file "$WORKDIR/logs.tar.gz" "$OUTPUT/logs/logs_$JOB.tar.gz" || echo "WARNING: cannot store the logs"
echo "all done in $SECONDS s"
