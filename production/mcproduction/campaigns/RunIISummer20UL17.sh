# 2017: MiniAODv2 and NanoAODv15
ECM=13000
TUNE=MCTunes2017
PILEUP_DATASET=/Neutrino_E-10_gun/RunIISummer20ULPrePremix-UL17_106X_mc2017_realistic_v6-v3/PREMIX

step GEN el7 slc7_amd64_gcc700 CMSSW_10_6_17_patch1 \
    --step LHE,GEN \
    --eventcontent RAWSIM,LHE \
    --datatier GEN,LHE \
    --conditions 106X_mc2017_realistic_v6 \
    --beamspot Realistic25ns13TeVEarly2017Collision \
    --geometry DB:Extended \
    --era Run2_2017 \
    --customise_commands "process.source.numberEventsInLuminosityBlock=cms.untracked.uint32(100)"

step SIM el7 slc7_amd64_gcc700 CMSSW_10_6_17_patch1 \
    --step SIM \
    --eventcontent RAWSIM \
    --datatier GEN-SIM \
    --conditions 106X_mc2017_realistic_v6 \
    --beamspot Realistic25ns13TeVEarly2017Collision \
    --geometry DB:Extended \
    --era Run2_2017 \
    --runUnscheduled

step DIGI el7 slc7_amd64_gcc700 CMSSW_10_6_17_patch1 \
    --step DIGI,DATAMIX,L1,DIGI2RAW \
    --eventcontent PREMIXRAW \
    --datatier GEN-SIM-DIGI \
    --datamix PreMix \
    --procModifiers premix_stage2 \
    --conditions 106X_mc2017_realistic_v6 \
    --geometry DB:Extended \
    --era Run2_2017 \
    --runUnscheduled

step HLT el7 slc7_amd64_gcc630 CMSSW_9_4_14_UL_patch1 \
    --step HLT:2e34v40 \
    --eventcontent RAWSIM \
    --datatier GEN-SIM-RAW \
    --conditions 94X_mc2017_realistic_v15 \
    --geometry DB:Extended \
    --era Run2_2017 \
    --customise_commands "process.source.bypassVersionCheck = cms.untracked.bool(True)"

step RECO el7 slc7_amd64_gcc700 CMSSW_10_6_17_patch1 \
    --step RAW2DIGI,L1Reco,RECO,RECOSIM \
    --eventcontent AODSIM \
    --datatier AODSIM \
    --conditions 106X_mc2017_realistic_v6 \
    --geometry DB:Extended \
    --era Run2_2017 \
    --runUnscheduled

step MINI el7 slc7_amd64_gcc700 CMSSW_10_6_20 \
    --step PAT \
    --eventcontent MINIAODSIM \
    --datatier MINIAODSIM \
    --procModifiers run2_miniAOD_UL \
    --conditions 106X_mc2017_realistic_v9 \
    --geometry DB:Extended \
    --era Run2_2017 \
    --runUnscheduled

step NANO el8 el8_amd64_gcc12 CMSSW_15_0_15_patch4 \
    --step NANO \
    --eventcontent NANOAODSIM \
    --datatier NANOAODSIM \
    --conditions 150X_mc2017_realistic_v1 \
    --era Run2_2017,run2_nanoAOD_106Xv2
