#!/bin/bash
# Run one step of the chain. Called by run_chain.sh inside the right container.
# Usage: run_step.sh STEP INPUT_FILE   (INPUT_FILE is "none" for the first step)
STEP=$1 INPUT=$2
source ./job.env
source "$MCPROD_DIR/lib.sh"
WANT_STEP=$STEP
load_campaign "$MCPROD_DIR/campaigns/$CAMPAIGN.sh"
RELEASE=${STEP_RELEASE[$STEP]}
CFG=${STEP}_cfg.py

echo "step $STEP: $RELEASE on $(cat /etc/redhat-release)"
source /cvmfs/cms.cern.ch/cmsset_default.sh
export SCRAM_ARCH=${STEP_ARCH[$STEP]}

if [ "$STEP" = NANO ] && [ "$HAS_REWEIGHTING" = true ]; then
    # The standard release loses the reweighting weights, see build_nano_release.sh
    AREA=nano/$RELEASE
    if [ ! -d "$AREA" ]; then
        mkdir -p nano && tar -xzf "$NANO_RELEASE_DIR/$RELEASE.tar.gz" -C nano || die "cannot unpack the NanoAOD release"
        ( cd "$AREA/src" && scram b ProjectRename ) || die "cannot set up the NanoAOD release"
    fi
    grep -q isUngroupedWeight "$AREA/src/PhysicsTools/NanoAOD/plugins/GenWeightsTableProducer.cc" \
        || die "the NanoAOD release has no reweighting fix"
else
    AREA=$RELEASE
    [ -d "$AREA" ] || scram p CMSSW "$RELEASE" || die "cannot set up $RELEASE"
fi

if [ "$STEP" = GEN ]; then
    mkdir -p "$AREA/src/Configuration/GenProduction/python"
    CONCURRENT=False; [ "$THREADS" -gt 1 ] && CONCURRENT=True
    sed -e "s|@GRIDPACK@|$WORKDIR/gridpack.tar.xz|; s|@EVENTS@|$EVENTS|; s|@CONCURRENT@|$CONCURRENT|" \
        -e "s|@TUNE@|$TUNE|; s|@ECM@|$ECM|" "$MCPROD_DIR/fragment.py" \
        > "$AREA/src/Configuration/GenProduction/python/signal.py"
fi
cd "$AREA/src" || die "no release area"
eval "$(scram runtime -sh)"
if [ "$STEP" = GEN ]; then scram b || die "cannot build the fragment"; fi
cd "$WORKDIR" || die "no work area"

DRIVER=(--mc --no_exec --python_filename "$CFG" --fileout "file:$STEP.root"
        --customise Configuration/DataProcessing/Utils.addMonitoring)
NEV=$EVENTS
if [ "$STEP" = GEN ]; then
    DRIVER=(Configuration/GenProduction/python/signal.py "${DRIVER[@]}")
else
    DRIVER+=(--filein "file:$INPUT")
    [ -n "$PROCESS_EVENTS" ] && NEV=$PROCESS_EVENTS
fi
[ "$STEP" = DIGI ] && DRIVER+=(--pileup_input "$PILEUP_FILES")
cmsDriver.py "${DRIVER[@]}" "${STEP_ARGS[@]}" -n "$NEV" || die "cmsDriver.py failed for $STEP"

if [ "$STEP" = GEN ]; then
    cat >> "$CFG" <<P

process.source.firstLuminosityBlock = cms.untracked.uint32($FIRST_LUMI)
process.RandomNumberGeneratorService.externalLHEProducer.initialSeed = $SEED
P
fi
if [ "$LEGACY_SEEDS" != true ]; then
    # Give every random engine its own sequence in every job
    cat >> "$CFG" <<P

if hasattr(process, 'RandomNumberGeneratorService'):
    for _name, _pset in process.RandomNumberGeneratorService.parameters_().items():
        if _name != 'externalLHEProducer' and hasattr(_pset, 'initialSeed'):
            _pset.initialSeed = cms.untracked.uint32(_pset.initialSeed.value() % 800000000 + $SEED)
P
fi

# The 2017 trigger release crashes in the first events if it has more than one
# thread. It has only one stream, so more threads hardly make it faster.
if [ "$STEP" = HLT ] && [[ $RELEASE == CMSSW_9_4_* ]]; then THREADS=1; fi
ARGS=(); [ "$THREADS" -gt 1 ] && ARGS=(--numThreads "$THREADS")
cmsRun "${ARGS[@]}" "$CFG" || die "cmsRun failed for $STEP"
[ -s "$STEP.root" ] || die "$STEP.root was not produced"

if [ "$STEP" = NANO ]; then
    python3 "$MCPROD_DIR/check_nano.py" NANO.root "$NEV" "$HAS_REWEIGHTING" || die "the NanoAOD file is not valid"
fi
