#!/bin/bash
# Build the NanoAOD releases with the reweighting fix. This is only needed for
# gridpacks with a reweighting card. Run it once on lxplus.
#
# CMSSW_15 takes everything at the start of the LHE header for scale variations.
# In our gridpacks the header starts with the MadGraph reweighting points, so
# LHEReweightingWeight ends up empty. patches/nano_lhe_reweighting.patch fixes it.
#
# Usage: build_nano_release.sh [RELEASE ...]   (default: all that the campaigns use)
MCPROD_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
source "$MCPROD_DIR/lib.sh"; source "$MCPROD_DIR/config.sh"
ARCH=el8_amd64_gcc12

if [ "$1" = --inside ]; then
    RELEASE=$2
    source /cvmfs/cms.cern.ch/cmsset_default.sh; export SCRAM_ARCH=$ARCH
    scram p CMSSW "$RELEASE" || die "cannot set up $RELEASE"
    cd "$RELEASE/src" && eval "$(scram runtime -sh)"
    mkdir -p PhysicsTools
    for base in "$CMSSW_RELEASE_BASE" "$CMSSW_FULL_RELEASE_BASE"; do
        [ -d "$base/src/PhysicsTools/NanoAOD/plugins" ] && cp -r "$base/src/PhysicsTools/NanoAOD" PhysicsTools/ && break
    done
    chmod -R u+w PhysicsTools
    patch -p1 < "$MCPROD_DIR/patches/nano_lhe_reweighting.patch" || die "the patch does not apply to $RELEASE"
    scram b -j "${BUILD_JOBS:-4}" || die "build failed"
    exit 0
fi

RELEASES=("$@")
[ $# -gt 0 ] || RELEASES=($(grep -h '^step NANO' "$MCPROD_DIR"/campaigns/*.sh | awk '{print $5}' | sort -u))
mkdir -p "$NANO_RELEASE_DIR"
for RELEASE in "${RELEASES[@]}"; do
    BUILD=$(mktemp -d); echo "building $RELEASE in $BUILD"
    ( cd "$BUILD" && in_container el8 bash "$MCPROD_DIR/build_nano_release.sh" --inside "$RELEASE" ) > "$BUILD/build.log" 2>&1 \
        || { tail -n 30 "$BUILD/build.log"; die "building $RELEASE failed, see $BUILD/build.log"; }
    tar -czf "$NANO_RELEASE_DIR/$RELEASE.tar.gz" -C "$BUILD" --exclude="$RELEASE/tmp" "$RELEASE" || die "cannot pack $RELEASE"
    ls -lh "$NANO_RELEASE_DIR/$RELEASE.tar.gz"
done
