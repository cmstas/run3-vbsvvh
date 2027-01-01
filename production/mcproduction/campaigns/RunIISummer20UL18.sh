# 2018: MiniAODv2 and NanoAODv15
ECM=13000
TUNE=MCTunes2017
PILEUP_DATASET=/Neutrino_E-10_gun/RunIISummer20ULPrePremix-UL18_106X_upgrade2018_realistic_v11_L1v1-v2/PREMIX

step GEN el7 slc7_amd64_gcc700 CMSSW_10_6_17_patch1 \
    --step LHE,GEN \
    --eventcontent RAWSIM,LHE \
    --datatier GEN,LHE \
    --conditions 106X_upgrade2018_realistic_v4 \
    --beamspot Realistic25ns13TeVEarly2018Collision \
    --geometry DB:Extended \
    --era Run2_2018 \
    --customise_commands "process.source.numberEventsInLuminosityBlock=cms.untracked.uint32(100)"

step SIM el7 slc7_amd64_gcc700 CMSSW_10_6_17_patch1 \
    --step SIM \
    --eventcontent RAWSIM \
    --datatier GEN-SIM \
    --conditions 106X_upgrade2018_realistic_v11_L1v1 \
    --beamspot Realistic25ns13TeVEarly2018Collision \
    --geometry DB:Extended \
    --era Run2_2018 \
    --runUnscheduled

step DIGI el7 slc7_amd64_gcc700 CMSSW_10_6_17_patch1 \
    --step DIGI,DATAMIX,L1,DIGI2RAW \
    --eventcontent PREMIXRAW \
    --datatier GEN-SIM-DIGI \
    --datamix PreMix \
    --procModifiers premix_stage2 \
    --conditions 106X_upgrade2018_realistic_v11_L1v1 \
    --geometry DB:Extended \
    --era Run2_2018 \
    --runUnscheduled

step HLT el7 slc7_amd64_gcc700 CMSSW_10_2_16_UL \
    --step HLT:2018v32 \
    --eventcontent RAWSIM \
    --datatier GEN-SIM-RAW \
    --conditions 102X_upgrade2018_realistic_v15 \
    --geometry DB:Extended \
    --era Run2_2018 \
    --customise_commands "process.source.bypassVersionCheck = cms.untracked.bool(True)"

step RECO el7 slc7_amd64_gcc700 CMSSW_10_6_17_patch1 \
    --step RAW2DIGI,L1Reco,RECO,RECOSIM,EI \
    --eventcontent AODSIM \
    --datatier AODSIM \
    --conditions 106X_upgrade2018_realistic_v11_L1v1 \
    --geometry DB:Extended \
    --era Run2_2018 \
    --runUnscheduled

step MINI el7 slc7_amd64_gcc700 CMSSW_10_6_20 \
    --step PAT \
    --eventcontent MINIAODSIM \
    --datatier MINIAODSIM \
    --procModifiers run2_miniAOD_UL \
    --conditions 106X_upgrade2018_realistic_v16_L1v1 \
    --geometry DB:Extended \
    --era Run2_2018 \
    --runUnscheduled

step NANO el8 el8_amd64_gcc12 CMSSW_15_0_15_patch4 \
    --step NANO \
    --eventcontent NANOAODSIM \
    --datatier NANOAODSIM \
    --conditions 150X_mc2018_realistic_v1 \
    --era Run2_2018,run2_nanoAOD_106Xv2
