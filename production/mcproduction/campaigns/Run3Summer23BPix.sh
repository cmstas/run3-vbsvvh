# 2023BPix: MiniAODv4 and NanoAODv15
ECM=13600
TUNE=MCTunesRun3ECM13p6TeV
PILEUP_DATASET=/Neutrino_E-10_gun/Run3Summer21PrePremix-Summer23BPix_130X_mcRun3_2023_realistic_postBPix_v1-v1/PREMIX

step GEN el8 el8_amd64_gcc11 CMSSW_13_0_20 \
    --step LHE,GEN,SIM \
    --eventcontent RAWSIM,LHE \
    --datatier GEN-SIM,LHE \
    --conditions 130X_mcRun3_2023_realistic_postBPix_v6 \
    --beamspot Realistic25ns13p6TeVEarly2023Collision \
    --geometry DB:Extended \
    --era Run3_2023 \
    --customise_commands "process.source.numberEventsInLuminosityBlock=cms.untracked.uint32(100)"

step DIGI el8 el8_amd64_gcc11 CMSSW_13_0_14 \
    --step DIGI,DATAMIX,L1,DIGI2RAW,HLT:2023v12 \
    --eventcontent PREMIXRAW \
    --datatier GEN-SIM-RAW \
    --datamix PreMix \
    --procModifiers premix_stage2 \
    --conditions 130X_mcRun3_2023_realistic_postBPix_v6 \
    --geometry DB:Extended \
    --era Run3_2023

step RECO el8 el8_amd64_gcc11 CMSSW_13_0_14 \
    --step RAW2DIGI,L1Reco,RECO,RECOSIM \
    --eventcontent AODSIM \
    --datatier AODSIM \
    --conditions 130X_mcRun3_2023_realistic_postBPix_v6 \
    --geometry DB:Extended \
    --era Run3_2023

step MINI el8 el8_amd64_gcc11 CMSSW_13_0_14 \
    --step PAT \
    --eventcontent MINIAODSIM \
    --datatier MINIAODSIM \
    --conditions 130X_mcRun3_2023_realistic_postBPix_v6 \
    --geometry DB:Extended \
    --era Run3_2023

step NANO el8 el8_amd64_gcc12 CMSSW_15_0_15_patch4 \
    --step NANO \
    --scenario pp \
    --eventcontent NANOAODSIM \
    --datatier NANOAODSIM \
    --conditions 150X_mcRun3_2023_realistic_postBPix_v1 \
    --era Run3_2023,run3_nanoAOD_pre142X
