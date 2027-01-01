#!/bin/bash
# Submit signal production jobs to HTCondor on lxplus.
MCPROD_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
source "$MCPROD_DIR/lib.sh"; source "$MCPROD_DIR/config.sh"

usage() {
    cat <<U
Usage: $0 -g GRIDPACK -c CAMPAIGN -s SAMPLE -t TAG [options]
  -g, --gridpack FILE    full path or URL of the gridpack
  -c, --campaign NAME    one of: $(cd "$MCPROD_DIR/campaigns" && ls | sed 's/\.sh$//' | tr '\n' ' ')
  -s, --sample NAME      sample name, e.g. VBSWWH_OS_C2V_1p0_C3_1p0
  -t, --tag TAG          name of this production, used in the output path
  -n, --events N         events per job (default 1000)
  -j, --jobs N           number of jobs (default 1)
      --first-job N      number of the first job (default 0). To add events to a
                         sample, continue from the last job number that was used:
                         the number is part of the output file names.
      --threads N        threads (and CPUs) per job, at most 10 (default 4)
      --memory MB        memory per job (default 3000 per thread, at least 5000)
      --flavour NAME     maximum run time (default tomorrow, which is 1 day)
      --dry-run          check everything, but do not take seeds and do not submit
U
    exit "${1:-1}"
}

GRIDPACK= CAMPAIGN= SAMPLE= TAG= EVENTS=1000 JOBS=1 FIRST_JOB=0 THREADS=4 MEMORY= FLAVOUR=tomorrow DRY_RUN=false
while [ $# -gt 0 ]; do
    case $1 in
        -g|--gridpack) GRIDPACK=$2; shift 2 ;;
        -c|--campaign) CAMPAIGN=$2; shift 2 ;;
        -s|--sample) SAMPLE=$2; shift 2 ;;
        -t|--tag) TAG=$2; shift 2 ;;
        -n|--events) EVENTS=$2; shift 2 ;;
        -j|--jobs) JOBS=$2; shift 2 ;;
        --first-job) FIRST_JOB=$2; shift 2 ;;
        --threads) THREADS=$2; shift 2 ;;
        --memory) MEMORY=$2; shift 2 ;;
        --flavour) FLAVOUR=$2; shift 2 ;;
        --dry-run) DRY_RUN=true; shift ;;
        -h|--help) usage 0 ;;
        *) echo "Unknown option $1"; usage ;;
    esac
done
[ -n "$GRIDPACK" ] && [ -n "$CAMPAIGN" ] && [ -n "$SAMPLE" ] && [ -n "$TAG" ] || usage
: "${MEMORY:=$(( THREADS > 1 ? 3000 * THREADS : 5000 ))}"
load_campaign "$MCPROD_DIR/campaigns/$CAMPAIGN.sh"

# Check everything the jobs need before submitting
check_name "$SAMPLE"; check_name "$TAG"
[[ $JOBS =~ ^[1-9][0-9]*$ && $FIRST_JOB =~ ^(0|[1-9][0-9]*)$ && $EVENTS =~ ^[1-9][0-9]*$ && $THREADS =~ ^[1-9][0-9]*$ ]] \
    || die "jobs, events, threads and first job have to be numbers"
[ "$EVENTS" -le 10000 ] || die "at most 10000 events per job"
[ "$THREADS" -le "$SEEDS_PER_JOB" ] || die "at most $SEEDS_PER_JOB threads per job"
[[ $GRIDPACK == *.tar.xz ]] || die "the gridpack has to be a .tar.xz file, not '$GRIDPACK'"
case $GRIDPACK in
    *://*) ;;
    /*) [ -r "$GRIDPACK" ] || die "cannot read $GRIDPACK" ;;
    *) die "give the full path of the gridpack" ;;
esac
case $ECM-${GRIDPACK##*/} in
    13000-*13p6TeV*|13600-*13TeV*) die "the energy of the gridpack does not match $CAMPAIGN" ;;
esac
[ -s "$PILEUP_DIR/$CAMPAIGN.txt" ] || die "no pileup list, run ./make_pileup_list.sh $CAMPAIGN"
NANO_RELEASE=${STEP_RELEASE[NANO]}
PROXY=${X509_USER_PROXY:-/tmp/x509up_u$(id -u)}
voms-proxy-info -file "$PROXY" -exists -valid 48:00 2> /dev/null \
    || die "no proxy valid for 48 hours, run: voms-proxy-init --voms cms --valid 192:00"

OUTPUT=$OUTPUT_BASE/$TAG/$CAMPAIGN/$SAMPLE
check_path "$GRIDPACK"
TASK=$TASKS_DIR/$TAG/$CAMPAIGN/$SAMPLE/jobs_${FIRST_JOB}_$(( FIRST_JOB + JOBS - 1 ))
[ ! -e "$TASK" ] || die "$TASK already exists, these jobs were prepared before"
# Two batches with a common job number would overwrite each other
for old in "$TASKS_DIR/$TAG/$CAMPAIGN/$SAMPLE"/jobs_*; do
    [ -d "$old" ] || continue
    IFS=_ read -r _ first last <<< "$(basename "$old")"
    if [ "$FIRST_JOB" -le "$last" ] && [ $(( FIRST_JOB + JOBS - 1 )) -ge "$first" ]; then
        die "job numbers overlap with $old, use --first-job $(( last + 1 ))"
    fi
done

echo "jobs:       $JOBS x $EVENTS events, numbers $FIRST_JOB to $(( FIRST_JOB + JOBS - 1 ))"
echo "job folder: $TASK"
echo "output:     $OUTPUT"
if [ "$DRY_RUN" = true ]; then echo "dry run: all checks passed, nothing was submitted"; exit 0; fi

FIRST_SEED=$("$MCPROD_DIR/seed_log.sh" reserve "$JOBS" "$FIRST_JOB" "$EVENTS" "$CAMPAIGN" "$SAMPLE" "$TAG" "$GRIDPACK") && [ -n "$FIRST_SEED" ] || exit 1
echo "seeds:      $FIRST_SEED to $(( FIRST_SEED + JOBS * SEEDS_PER_JOB - 1 )), added to the seed log"

mkdir -p "$TASK/condor" || die "cannot create $TASK"
[ "$PROXY" -ef "$JOB_PROXY" ] || install -m 600 "$PROXY" "$JOB_PROXY" || die "cannot copy the proxy to $JOB_PROXY"

# The package has the scripts and only the pileup list needed. It also has the
# patched NanoAOD release, if there is one: jobs use it for gridpacks with reweighting.
tar -cf "$TASK/package.tar" -C "$MCPROD_DIR" lib.sh config.sh run_chain.sh run_step.sh check_nano.py fragment.py "campaigns/$CAMPAIGN.sh"
tar -rf "$TASK/package.tar" --transform 's|^|pileup/|' -C "$PILEUP_DIR" "$CAMPAIGN.txt"
if [ -s "$NANO_RELEASE_DIR/$NANO_RELEASE.tar.gz" ]; then
    tar -rf "$TASK/package.tar" --transform 's|^|nano_releases/|' -C "$NANO_RELEASE_DIR" "$NANO_RELEASE.tar.gz"
fi
gzip "$TASK/package.tar"

cat > "$TASK/job.sh" <<J
#!/bin/bash
mkdir mcprod && tar -xzf package.tar.gz -C mcprod || exit 1
export X509_USER_PROXY=$JOB_PROXY
export PILEUP_DIR=\$PWD/mcprod/pileup NANO_RELEASE_DIR=\$PWD/mcprod/nano_releases
./mcprod/run_chain.sh -g "$GRIDPACK" -c $CAMPAIGN -o "$OUTPUT" -n $EVENTS -j \$1 --seed \$(( $FIRST_SEED + (\$1 - $FIRST_JOB) * $SEEDS_PER_JOB )) --threads $THREADS --workdir "\$PWD/work"
J
chmod +x "$TASK/job.sh"

# No container is requested here: run_chain.sh starts the right one for each step
cat > "$TASK/submit.sub" <<J
universe              = vanilla
JobNumber             = \$(Process) + $FIRST_JOB
executable            = job.sh
arguments             = \$INT(JobNumber)
transfer_input_files  = package.tar.gz
transfer_output_files = ""
should_transfer_files = YES
log                   = condor/jobs.log
output                = condor/\$INT(JobNumber).out
error                 = condor/\$INT(JobNumber).err
request_cpus          = $THREADS
request_memory        = $MEMORY MB
request_disk          = 20 GB
+JobFlavour           = "$FLAVOUR"
on_exit_remove        = (ExitBySignal == False) && (ExitCode == 0)
max_retries           = 2
queue $JOBS
J

cd "$TASK" && condor_submit submit.sub \
    || die "condor_submit failed. The seeds are reserved, so you can run it again in $TASK"
