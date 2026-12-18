# Quick test of TrueMuoniumFilter: single eta mesons from a particle gun in place of soft QCD, no conditions needed.
import FWCore.ParameterSet.Config as cms
from argparse import ArgumentParser

parser = ArgumentParser(description='Test of TrueMuoniumFilter')
parser.add_argument('--maxEvents', type=int, default=200)
parser.add_argument('--threads', type=int, default=1)
parser.add_argument('--outputFile', default='testTrueMuoniumFilter.root')
options = parser.parse_args()

process = cms.Process('TEST')
process.load('FWCore.MessageService.MessageLogger_cfi')
process.load('SimGeneral.HepPDTESSource.pythiapdt_cfi')
process.load('Configuration.StandardSequences.Generator_cff')
process.load('IOMC.EventVertexGenerators.VtxSmearedGauss_cfi')
process.load('IOMC.RandomEngine.IOMC_cff')

process.source = cms.Source('EmptySource')
process.maxEvents.input = options.maxEvents
process.options.numberOfThreads = options.threads
process.options.numberOfConcurrentLuminosityBlocks = 1  # generators synchronise on luminosity blocks
process.MessageLogger.cerr.FwkReport.reportEvery = 1000

process.generator = cms.EDFilter('Pythia8PtGun',
    maxEventsToPrint = cms.untracked.int32(0),
    pythiaPylistVerbosity = cms.untracked.int32(0),
    pythiaHepMCVerbosity = cms.untracked.bool(False),
    PGunParameters = cms.PSet(
        ParticleID = cms.vint32(221),
        AddAntiParticle = cms.bool(False),
        MinPt = cms.double(12.),
        MaxPt = cms.double(40.),
        MinEta = cms.double(-2.5),
        MaxEta = cms.double(2.5),
        MinPhi = cms.double(-3.14159265359),
        MaxPhi = cms.double(3.14159265359)
    ),
    PythiaParameters = cms.PSet(parameterSets = cms.vstring())
)
process.ProductionFilterSequence = cms.Sequence(process.generator)

process.output = cms.OutputModule('PoolOutputModule',
    fileName = cms.untracked.string(options.outputFile),
    SelectEvents = cms.untracked.PSet(SelectEvents = cms.vstring('generation_step')),
    outputCommands = cms.untracked.vstring('drop *', 'keep *_genParticles_*_*', 'keep GenFilterInfo_*_*_*')
)

process.generation_step = cms.Path(process.ProductionFilterSequence + process.genParticles)
process.output_step = cms.EndPath(process.output)

from GeneratorInterface.TrueMuonium.customiseTrueMuonium import customiseTrueMuoniumGen
process = customiseTrueMuoniumGen(process)
