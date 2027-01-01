#!/bin/bash
# Build gridpacks on HTCondor, one job for each folder of cards.
#
# Usage: submit_gridpacks.sh [--dry-run] [--cores N] CARD_FOLDER ...
#
# Each job uses 16 cores, or N. More cores make a job faster, but it can wait
# longer in the queue.
#
# Example, all signals of one coupling point for Run 3:
#   ./submit_gridpacks.sh ../genproductions/bin/MadGraph5_aMCatNLO/cards/run3_13p6TeV/C2W_1p5_C2Z_1p5_C3_1p0/*
#
# The gridpacks go to GRIDPACK_BASE (see config.sh), with the same subfolders.
MCPROD_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
source "$MCPROD_DIR/lib.sh"; source "$MCPROD_DIR/config.sh"
GENPROD=$(cd "$MCPROD_DIR/../genproductions" && pwd) || exit 1
CORES=16

DRY_RUN=false
while [ $# -gt 0 ]; do
    case $1 in
        --dry-run) DRY_RUN=true; shift ;;
        --cores) CORES=${2:-}; shift; [ $# = 0 ] || shift ;;
        *) break ;;
    esac
done
[[ $CORES =~ ^[1-9][0-9]?$ ]] || die "the number of cores is not valid: $CORES"
[ $# -gt 0 ] || { sed -n '2,/^MCPROD_DIR/{/^#/s/^# \{0,1\}//p}' "${BASH_SOURCE[0]}"; exit 1; }
PROXY=${X509_USER_PROXY:-/tmp/x509up_u$(id -u)}
voms-proxy-info -file "$PROXY" -exists -valid 48:00 2> /dev/null \
    || die "no proxy valid for 48 hours, run: voms-proxy-init --voms cms --valid 192:00"

# Check all the folders before submitting the first job
FOLDERS=()
for folder in "$@"; do
    folder=$(cd "$folder" 2> /dev/null && pwd) || die "no such folder"
    name=$(basename "$folder")
    check_name "$name"
    [[ $folder == "$GENPROD"/bin/MadGraph5_aMCatNLO/cards/* ]] || die "$folder is not in the cards folder"
    [ -s "$folder/${name}_run_card.dat" ] && [ -s "$folder/${name}_proc_card.dat" ] || die "$folder has no cards called ${name}_*_card.dat"
    [ ! -e "$TASKS_DIR/gridpacks/$name" ] || die "$TASKS_DIR/gridpacks/$name already exists, this gridpack was submitted before"
    FOLDERS+=("$folder")
done

if [ "$DRY_RUN" = false ]; then
    [ "$PROXY" -ef "$JOB_PROXY" ] || install -m 600 "$PROXY" "$JOB_PROXY" || die "cannot copy the proxy to $JOB_PROXY"
fi
for folder in "${FOLDERS[@]}"; do
    name=$(basename "$folder")
    cards=${folder#"$GENPROD/bin/MadGraph5_aMCatNLO/"}
    output=$GRIDPACK_BASE/$(dirname "${cards#cards/}")
    task=$TASKS_DIR/gridpacks/$name
    # The gridpack has to match the system of the generator step
    ebeam=$(awk '$3 == "ebeam1" { printf "%d", $1 }' "$folder/${name}_run_card.dat")
    case $ebeam in
        6500) os=el7 ;;
        6800) os=el8 ;;
        *) die "$name: the beam energy has to be 6500 or 6800 GeV" ;;
    esac
    echo "$name: $os, output $output"
    if [ "$DRY_RUN" = true ]; then continue; fi

    mkdir -p "$task" || die "cannot create $task"
    tar -czf "$task/package.tar.gz" -C "$MCPROD_DIR/.." mcproduction/lib.sh genproductions/Utilities genproductions/MetaData \
        --exclude='genproductions/bin/MadGraph5_aMCatNLO/cards' genproductions/bin/MadGraph5_aMCatNLO || die "cannot pack the scripts"
    tar -czf "$task/cards.tar.gz" -C "$GENPROD/.." "genproductions/bin/MadGraph5_aMCatNLO/$cards" || die "cannot pack the cards"
    cat > "$task/job.sh" <<J
#!/bin/bash
tar -xzf package.tar.gz && tar -xzf cards.tar.gz || exit 1
source mcproduction/lib.sh
export X509_USER_PROXY=$JOB_PROXY HOME=\$PWD NB_CORE=$CORES
cd genproductions/bin/MadGraph5_aMCatNLO || exit 1
# "pdmv" means: run on this machine, with NB_CORE cores
in_container $os ./gridpack_generation.sh $name $cards pdmv || die "the gridpack was not built"
gridpack=\$(ls ${name}_*_tarball.tar.xz) && tar -tJf "\$gridpack" > /dev/null || die "the gridpack is not readable"
copy_file "\$PWD/\$gridpack" "$output/\$gridpack" || die "cannot store the gridpack"
grep -a -m 1 "Cross-section :" $name.log
echo "all done in \$SECONDS s: $output/\$gridpack"
J
    chmod +x "$task/job.sh"
    cat > "$task/submit.sub" <<J
universe              = vanilla
executable            = job.sh
transfer_input_files  = package.tar.gz, cards.tar.gz
transfer_output_files = ""
should_transfer_files = YES
log                   = job.log
output                = job.out
error                 = job.err
request_cpus          = $CORES
request_disk          = 20 GB
+JobFlavour           = "tomorrow"
queue
J
    ( cd "$task" && condor_submit submit.sub ) || die "condor_submit failed in $task"
done
