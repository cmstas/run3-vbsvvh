import FWCore.ParameterSet.Config as cms

# The @...@ fields are filled in by run_step.sh

externalLHEProducer = cms.EDProducer(
    "ExternalLHEProducer",
    args=cms.vstring("@GRIDPACK@"),
    nEvents=cms.untracked.uint32(@EVENTS@),
    generateConcurrently=cms.untracked.bool(@CONCURRENT@),
    numberOfParameters=cms.uint32(1),
    outputFile=cms.string("cmsgrid_final.lhe"),
    scriptName=cms.FileInPath("GeneratorInterface/LHEInterface/data/run_generic_tarball_cvmfs.sh")
)

from Configuration.Generator.Pythia8CommonSettings_cfi import *
from Configuration.Generator.@TUNE@.PythiaCP5Settings_cfi import *
from Configuration.Generator.PSweightsPythia.PythiaPSweightsSettings_cfi import *

generator = cms.EDFilter(
    "Pythia8ConcurrentHadronizerFilter",
    maxEventsToPrint=cms.untracked.int32(1),
    pythiaPylistVerbosity=cms.untracked.int32(1),
    filterEfficiency=cms.untracked.double(1.),
    pythiaHepMCVerbosity=cms.untracked.bool(False),
    comEnergy=cms.double(@ECM@.),
    PythiaParameters=cms.PSet(
        pythia8CommonSettingsBlock,
        pythia8CP5SettingsBlock,
        pythia8PSweightsSettingsBlock,
        processParameters=cms.vstring(
            "SpaceShower:dipoleRecoil = on",  # recommended for VBS topologies
        ),
        parameterSets=cms.vstring(
            "pythia8CommonSettings",
            "pythia8CP5Settings",
            "pythia8PSweightsSettings",
            "processParameters",
        )
    )
)

ProductionFilterSequence = cms.Sequence(generator)
