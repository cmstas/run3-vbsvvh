# Helper functions shared by the scripts in this folder.

die() { echo "ERROR: $*" >&2; exit 1; }

# Run a script inside the container of a given OS (el7, el8, ...).
in_container() {
    local os=$1; shift
    local wrapper=/cvmfs/cms.cern.ch/common/cmssw-$os
    [ -x "$wrapper" ] || die "$wrapper not found"
    "$wrapper" --command-to-run "$@"
}

# Read a campaign file. Fills STEPS, and STEP_OS / STEP_ARCH / STEP_RELEASE.
# If WANT_STEP is set, STEP_ARGS holds the cmsDriver.py options of that step.
load_campaign() {
    STEPS=(); STEP_ARGS=()
    declare -gA STEP_OS STEP_ARCH STEP_RELEASE
    step() {
        STEPS+=("$1"); STEP_OS[$1]=$2; STEP_ARCH[$1]=$3; STEP_RELEASE[$1]=$4
        if [ "$1" = "${WANT_STEP:-}" ]; then STEP_ARGS=("${@:5}"); fi
    }
    [ -r "$1" ] || die "campaign file $1 not found"
    source "$1"
}

# Copy a file between any two of davs://, root:// and local paths, with retries.
copy_file() {
    local src=$1 dst=$2 try s d
    for try in 1 2 3 4; do
        case "$src $dst" in
            *davs://*)
                s=$src; d=$dst
                [[ $s == *://* ]] || s=file://$(readlink -f "$s")
                [[ $d == *://* ]] || d=file://$(readlink -f "$(dirname "$d")")/$(basename "$d")
                env -i X509_USER_PROXY="${X509_USER_PROXY:-}" PATH=/usr/bin:/bin \
                    gfal-copy -p -f -t 7200 --checksum ADLER32 "$s" "$d" && return 0 ;;
            *root://*)
                xrdcp -f -p --cksum adler32 "$src" "$dst" && return 0 ;;
            *)
                mkdir -p "$(dirname "$dst")" && cp "$src" "$dst" && cmp -s "$src" "$dst" && return 0 ;;
        esac
        echo "copy attempt $try failed: $src -> $dst"
        [ $try = 4 ] || sleep $(( ${COPY_RETRY_WAIT:-120} * try ))
    done
    return 1
}

# Endless random bytes that depend only on the seed.
seeded_stream() { openssl enc -aes-256-ctr -nosalt -pass "pass:$1" < /dev/zero 2> /dev/null; }

# Every job owns 10 seeds, one per thread. Seeds have to stay below 8999999: above
# that, runcmsgrid.sh numbers its seeds in a way that repeats events.
SEEDS_PER_JOB=10
MAX_SEED=8999999
# submit.sh takes its seeds from the seed log, which starts here. The seeds below
# are for tests with run_chain.sh, and were used by the 2025 Run 2 production.
FIRST_LOGGED_SEED=100000

# Names of samples and tags go into paths and into the seed log
check_name() { [[ $1 =~ ^[A-Za-z0-9][A-Za-z0-9_.-]*$ ]] || die "use only letters, numbers and _ . - in names, not '$1'"; }
# The same for paths and URLs
check_path() { [[ $1 =~ ^[A-Za-z0-9_./:%+=~-]+$ ]] || die "use only letters, numbers and _ . / : % + = ~ - in paths, not '$1'"; }
