#!/bin/bash
# Hand out random seeds, so that no two jobs ever use the same ones.
#
# The seeds in use are listed on one page of the wiki of the GitHub repository.
# submit.sh calls this script: it takes the next free seeds, adds a line to the
# page and uploads it. GitHub refuses an upload that is not based on the latest
# version, so two people can never get the same seeds.
#
# Usage: seed_log.sh show      prints the page
#        seed_log.sh create    makes the page (only once)
#        seed_log.sh reserve JOBS FIRST_JOB EVENTS CAMPAIGN SAMPLE TAG GRIDPACK
#                              adds a line and prints its first seed
MCPROD_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
source "$MCPROD_DIR/lib.sh"; source "$MCPROD_DIR/config.sh"

PAGE=Signal-production-seed-log.md
TMP=$(mktemp -d) || die "cannot make a temporary folder"
trap 'rm -rf -- "${TMP:?}"' EXIT

# The author of a change is the GitHub account that uploads it. The email is a
# placeholder, because the wiki is public.
AUTHOR=seed-log EMAIL=seed-log@example.invalid
find_author() {
    local host
    [[ $SEED_LOG_REPO =~ ^(ssh://)?(git@github\.com)[:/] ]] || return 0
    host=${BASH_REMATCH[2]}
    # GitHub answers "Hi ACCOUNT! You've successfully authenticated ..."
    if [[ $(ssh -T "$host" 2>&1 < /dev/null) =~ Hi\ ([A-Za-z0-9-]+)! ]]; then
        AUTHOR=${BASH_REMATCH[1]} EMAIL=${BASH_REMATCH[1]}@users.noreply.github.com
    fi
}
log_git() {
    git -C "$TMP/log" -c user.name="$AUTHOR" -c user.email="$EMAIL" \
        -c commit.gpgsign=false -c core.hooksPath=/dev/null "$@"
}

# Get the latest version of the page
download() {
    rm -rf -- "${TMP:?}/log"
    git clone -q ${SEED_LOG_BRANCH:+--single-branch --branch "$SEED_LOG_BRANCH"} "$SEED_LOG_REPO" "$TMP/log" 2> "$TMP/error" \
        || die "cannot download the seed log from $SEED_LOG_REPO, nothing was submitted.
$(cat "$TMP/error")
Check your GitHub key and your access. If the wiki has no page yet, see the README."
}

# Print the last seed in use. Fails if the page was damaged.
last_seed() {
    local last=$(( FIRST_LOGGED_SEED - 1 )) first end rest highest
    [ -s "$TMP/log/$PAGE" ] || die "the seed log has no page $PAGE, see the README"
    while IFS='|' read -r _ first end rest; do
        first=${first//[[:space:]]/} end=${end//[[:space:]]/}
        [[ $first =~ ^[1-9][0-9]*$ && $end =~ ^[1-9][0-9]*$ ]] && [ "$first" -eq $(( last + 1 )) ] && [ "$end" -gt "$first" ] \
            || die "the seed log is damaged near seed $(( last + 1 )). Restore the page from its history in the wiki."
        last=$end
    done < <(grep '^|' "$TMP/log/$PAGE" | tail -n +3)
    # Lines that were deleted are still in the history
    highest=$(log_git log -p --format= -- "$PAGE" | sed -nE 's/^\+\| *[0-9]+ *\| *([0-9]+) *\|.*/\1/p' | sort -n | tail -1)
    [ "${highest:-0}" -le "$last" ] || die "the seed log lost its last lines (up to seed $highest). Restore the page from its history in the wiki."
    echo "$last"
}

upload() { log_git add "$PAGE" && log_git commit -q -m "$1" && log_git push -q origin HEAD; }

case ${1:-} in
reserve)
    [ $# = 8 ] || die "usage: $0 reserve JOBS FIRST_JOB EVENTS CAMPAIGN SAMPLE TAG GRIDPACK"
    [[ $2 =~ ^[1-9][0-9]{0,5}$ ]] || die "the number of jobs is not valid: $2"
    [[ $3 =~ ^(0|[1-9][0-9]*)$ && $4 =~ ^[1-9][0-9]*$ ]] || die "the first job or the number of events is not valid: $3, $4"
    for name in "$5" "$6" "$7"; do check_name "$name"; done
    check_path "$8"
    # The wiki is public, so leave out the folder: it can contain a username
    GRIDPACK=${8##*/}
    # Version of the code, marked if files were changed since the last commit
    CODE=$(git -C "$MCPROD_DIR" rev-parse --short=9 HEAD 2> /dev/null) || CODE=unknown
    [ "$CODE" = unknown ] || git -C "$MCPROD_DIR" diff --quiet HEAD -- . || CODE="$CODE, changed"
    find_author
    failures=0
    while true; do
        download
        LAST=$(last_seed) || exit 1
        FIRST=$(( LAST + 1 )) END=$(( LAST + $2 * SEEDS_PER_JOB ))
        [ "$END" -le "$MAX_SEED" ] || die "only $(( (MAX_SEED - LAST) / SEEDS_PER_JOB )) jobs are left in the seed log"
        # The page can end without a new line if it was edited by hand
        [ -z "$(tail -c 1 "$TMP/log/$PAGE")" ] || echo >> "$TMP/log/$PAGE"
        echo "| $FIRST | $END | $7 | $5 | $6 | output_$3 to output_$(( $3 + $2 - 1 )) | $4 | \`$GRIDPACK\` | $CODE | $(date -u +%F) |" >> "$TMP/log/$PAGE"
        BEFORE=$(log_git rev-parse HEAD)
        if upload "Seeds $FIRST to $END: $7, $5, $6" > "$TMP/error" 2>&1; then echo "$FIRST"; exit 0; fi
        # Somebody else was faster if the page has changed: take the next seeds
        sleep $(( RANDOM % 3 + 1 ))
        NOW=$(log_git ls-remote origin HEAD 2> /dev/null | cut -f 1)
        [ -z "$SEED_LOG_BRANCH" ] || NOW=$(log_git ls-remote origin "refs/heads/$SEED_LOG_BRANCH" 2> /dev/null | cut -f 1)
        if [ -z "$NOW" ] || [ "$NOW" = "$BEFORE" ]; then failures=$(( failures + 1 )); fi
        [ "$failures" -lt 3 ] || die "cannot upload the seed log to $SEED_LOG_REPO, nothing was submitted.
$(cat "$TMP/error")"
    done ;;
show)
    download
    last_seed > /dev/null || exit 1
    cat "$TMP/log/$PAGE" ;;
create)
    download
    find_author
    [ -z "$(log_git log --oneline -- "$PAGE")" ] || die "the seed log exists already, or it was deleted: then restore it from its history in the wiki"
    cat > "$TMP/log/$PAGE" <<P
Random seeds used for signal production. \`production/mcproduction/submit.sh\` writes this page: **do not edit it**.

- **From a line to a file:** every file has $SEEDS_PER_JOB seeds, in order. The first file of a line has the first $SEEDS_PER_JOB seeds, the second file the next $SEEDS_PER_JOB, and so on. The files are \`TAG/CAMPAIGN/SAMPLE/MINIAOD/output_N.root\` and \`TAG/CAMPAIGN/SAMPLE/NANOAOD/output_N.root\`.
- **From an event to its seed:** divide the luminosity block number by 100, round down, and multiply by 10. This is the first seed of its file.

| First seed | Last seed | Tag | Campaign | Sample | Files | Events per file | Gridpack | Code | Date |
|---|---|---|---|---|---|---|---|---|---|
P
    upload "Create the seed log" 2> "$TMP/error" || die "cannot upload the seed log. $(cat "$TMP/error")"
    echo "created the page $PAGE in $SEED_LOG_REPO" ;;
*)
    sed -n '2,/^MCPROD_DIR/{/^#/s/^# \{0,1\}//p}' "${BASH_SOURCE[0]}"; exit 1 ;;
esac
