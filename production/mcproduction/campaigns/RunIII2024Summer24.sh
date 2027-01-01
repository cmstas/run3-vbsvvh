# 2024: MiniAODv6 and NanoAODv15
ECM=13600
TUNE=MCTunesRun3ECM13p6TeV
PILEUP_DATASET=/Neutrino_E-10_gun/RunIIISummer24PrePremix-Premixlib2024_140X_mcRun3_2024_realistic_v26-v1/PREMIX

step GEN el8 el8_amd64_gcc12 CMSSW_14_0_19 \
    --step LHE,GEN,SIM \
    --eventcontent RAWSIM,LHE \
    --datatier GEN-SIM,LHE \
    --conditions 140X_mcRun3_2024_realistic_v26 \
    --beamspot DBrealistic \
    --geometry DB:Extended \
    --era Run3_2024 \
    --customise_commands "process.source.numberEventsInLuminosityBlock=cms.untracked.uint32(100)"

step DIGI el8 el8_amd64_gcc12 CMSSW_14_0_21 \
    --step DIGI,DATAMIX,L1,DIGI2RAW,HLT:2024v14 \
    --eventcontent PREMIXRAW \
    --datatier GEN-SIM-RAW \
    --datamix PreMix \
    --procModifiers premix_stage2 \
    --conditions 140X_mcRun3_2024_realistic_v26 \
    --geometry DB:Extended \
    --era Run3_2024

step RECO el8 el8_amd64_gcc12 CMSSW_14_0_21 \
    --step RAW2DIGI,L1Reco,RECO,RECOSIM \
    --eventcontent AODSIM \
    --datatier AODSIM \
    --conditions 140X_mcRun3_2024_realistic_v26 \
    --geometry DB:Extended \
    --era Run3_2024

step MINI el8 el8_amd64_gcc12 CMSSW_15_0_2 \
    --step PAT \
    --eventcontent MINIAODSIM1 \
    --datatier MINIAODSIM \
    --conditions 150X_mcRun3_2024_realistic_v2 \
    --geometry DB:Extended \
    --era Run3_2024

step NANO el8 el8_amd64_gcc12 CMSSW_15_0_2 \
    --step NANO \
    --scenario pp \
    --eventcontent NANOAODSIM1 \
    --datatier NANOAODSIM \
    --conditions 150X_mcRun3_2024_realistic_v2 \
    --era Run3_2024
