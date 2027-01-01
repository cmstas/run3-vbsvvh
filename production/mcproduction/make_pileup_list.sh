#!/bin/bash
# Write a list of pileup files for a campaign. Needs a valid grid proxy.
# By default it only lists files with a copy at CERN, which lxplus jobs read fastest.
# Usage: make_pileup_list.sh CAMPAIGN [SITE]   (SITE "any" ignores the location)
MCPROD_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
source "$MCPROD_DIR/lib.sh"; source "$MCPROD_DIR/config.sh"
[ -n "$1" ] || die "usage: $0 CAMPAIGN [SITE]"
SITE=${2:-T2_CH_CERN}
MAX_FILES=10000    # some datasets have 500000 files, and a job only uses 5
load_campaign "$MCPROD_DIR/campaigns/$1.sh"
AT=; [ "$SITE" = any ] || AT=" site=$SITE"
das() { /cvmfs/cms.cern.ch/common/dasgoclient -query="$1"; }

# Asking for all files at once fails for the largest datasets, so take random blocks
BLOCKS=$(das "block dataset=$PILEUP_DATASET$AT" | grep '^/.*#' | shuf)
[ -n "$BLOCKS" ] || die "no files of $PILEUP_DATASET found at $SITE (is DAS slow? try again)"
FILES=() SKIPPED=0
for block in $BLOCKS; do
    mapfile -t new < <(das "file block=$block$AT" | grep '^/store/')
    [ ${#new[@]} -gt 0 ] || SKIPPED=$(( SKIPPED + 1 ))
    FILES+=("${new[@]}")
    [ ${#FILES[@]} -lt $MAX_FILES ] || break
done
[ ${#FILES[@]} -gt 0 ] || die "DAS returned no files of $PILEUP_DATASET"
[ $SKIPPED = 0 ] || echo "WARNING: DAS gave no files for $SKIPPED blocks, which were skipped"
mkdir -p "$PILEUP_DIR" || die "cannot create $PILEUP_DIR"
printf '%s\n' "${FILES[@]:0:$MAX_FILES}" > "$PILEUP_DIR/$1.txt"
echo "$PILEUP_DIR/$1.txt: $(wc -l < "$PILEUP_DIR/$1.txt") files"
