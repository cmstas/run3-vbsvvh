# 2016 preVFP: MiniAODv2 and NanoAODv15
ECM=13000
TUNE=MCTunes2017
PILEUP_DATASET=/Neutrino_E-10_gun/RunIISummer20ULPrePremix-UL16_106X_mcRun2_asymptotic_v13-v1/PREMIX

step GEN el7 slc7_amd64_gcc700 CMSSW_10_6_18 \
    --step LHE,GEN \
    --eventcontent RAWSIM,LHE \
    --datatier GEN,LHE \
    --conditions 106X_mcRun2_asymptotic_preVFP_v8 \
    --beamspot Realistic25ns13TeV2016Collision \
    --geometry DB:Extended \
    --era Run2_2016_HIPM \
    --customise_commands "process.source.numberEventsInLuminosityBlock=cms.untracked.uint32(100)"

step SIM el7 slc7_amd64_gcc700 CMSSW_10_6_17_patch1 \
    --step SIM \
    --eventcontent RAWSIM \
    --datatier GEN-SIM \
    --conditions 106X_mcRun2_asymptotic_preVFP_v8 \
    --beamspot Realistic25ns13TeV2016Collision \
    --geometry DB:Extended \
    --era Run2_2016_HIPM \
    --runUnscheduled

step DIGI el7 slc7_amd64_gcc700 CMSSW_10_6_17_patch1 \
    --step DIGI,DATAMIX,L1,DIGI2RAW \
    --eventcontent PREMIXRAW \
    --datatier GEN-SIM-DIGI \
    --datamix PreMix \
    --procModifiers premix_stage2 \
    --conditions 106X_mcRun2_asymptotic_preVFP_v8 \
    --geometry DB:Extended \
    --era Run2_2016_HIPM \
    --runUnscheduled

step HLT el7 slc7_amd64_gcc530 CMSSW_8_0_33_UL \
    --step HLT:25ns15e33_v4 \
    --eventcontent RAWSIM \
    --datatier GEN-SIM-RAW \
    --conditions 80X_mcRun2_asymptotic_2016_TrancheIV_v6 \
    --geometry DB:Extended \
    --era Run2_2016 \
    --outputCommand "keep *_mix_*_*,keep *_genPUProtons_*_*" \
    --inputCommands "keep *","drop *_*_BMTF_*","drop *PixelFEDChannel*_*_*_*" \
    --customise_commands "process.source.bypassVersionCheck = cms.untracked.bool(True)"

step RECO el7 slc7_amd64_gcc700 CMSSW_10_6_17_patch1 \
    --step RAW2DIGI,L1Reco,RECO,RECOSIM \
    --eventcontent AODSIM \
    --datatier AODSIM \
    --conditions 106X_mcRun2_asymptotic_preVFP_v8 \
    --geometry DB:Extended \
    --era Run2_2016_HIPM \
    --runUnscheduled

step MINI el7 slc7_amd64_gcc700 CMSSW_10_6_25 \
    --step PAT \
    --eventcontent MINIAODSIM \
    --datatier MINIAODSIM \
    --procModifiers run2_miniAOD_UL \
    --conditions 106X_mcRun2_asymptotic_preVFP_v11 \
    --geometry DB:Extended \
    --era Run2_2016_HIPM \
    --runUnscheduled

step NANO el8 el8_amd64_gcc12 CMSSW_15_0_15_patch4 \
    --step NANO \
    --eventcontent NANOAODSIM \
    --datatier NANOAODSIM \
    --conditions 150X_mcRun2_asymptotic_preVFP_v1 \
    --era Run2_2016_HIPM,run2_nanoAOD_106Xv2
