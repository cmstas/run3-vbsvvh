# 2022EE: MiniAODv4 and NanoAODv15
ECM=13600
TUNE=MCTunesRun3ECM13p6TeV
PILEUP_DATASET=/Neutrino_E-10_gun/Run3Summer21PrePremix-Summer22_124X_mcRun3_2022_realistic_v11-v2/PREMIX

step GEN el8 el8_amd64_gcc10 CMSSW_12_4_11_patch3 \
    --step LHE,GEN,SIM \
    --eventcontent RAWSIM,LHE \
    --datatier GEN-SIM,LHE \
    --conditions 124X_mcRun3_2022_realistic_postEE_v1 \
    --beamspot Realistic25ns13p6TeVEarly2022Collision \
    --geometry DB:Extended \
    --era Run3 \
    --customise_commands "process.source.numberEventsInLuminosityBlock=cms.untracked.uint32(100)"

step DIGI el8 el8_amd64_gcc10 CMSSW_12_4_14_patch3 \
    --step DIGI,DATAMIX,L1,DIGI2RAW,HLT:2022v14 \
    --eventcontent PREMIXRAW \
    --datatier GEN-SIM-RAW \
    --datamix PreMix \
    --procModifiers premix_stage2,siPixelQualityRawToDigi \
    --conditions 124X_mcRun3_2022_realistic_postEE_v1 \
    --geometry DB:Extended \
    --era Run3

step RECO el8 el8_amd64_gcc10 CMSSW_12_4_14_patch3 \
    --step RAW2DIGI,L1Reco,RECO,RECOSIM \
    --eventcontent AODSIM \
    --datatier AODSIM \
    --procModifiers siPixelQualityRawToDigi \
    --conditions 124X_mcRun3_2022_realistic_postEE_v1 \
    --geometry DB:Extended \
    --era Run3

step MINI el8 el8_amd64_gcc11 CMSSW_13_0_13 \
    --step PAT \
    --eventcontent MINIAODSIM \
    --datatier MINIAODSIM \
    --conditions 130X_mcRun3_2022_realistic_postEE_v6 \
    --geometry DB:Extended \
    --era Run3,run3_miniAOD_12X

step NANO el8 el8_amd64_gcc12 CMSSW_15_0_15_patch4 \
    --step NANO \
    --scenario pp \
    --eventcontent NANOAODSIM \
    --datatier NANOAODSIM \
    --conditions 150X_mcRun3_2022_realistic_postEE_v1 \
    --era Run3,run3_nanoAOD_pre142X
