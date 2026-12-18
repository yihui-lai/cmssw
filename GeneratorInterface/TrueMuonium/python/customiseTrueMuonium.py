import FWCore.ParameterSet.Config as cms

# Customisation functions of cmsDriver.py for the true-muonium signal; see README.md for the commands.


def customiseTrueMuoniumKeep(process):
    """Steps after GEN: keep the table of generator truth and weights in all output files."""
    for module in process.outputModules_().values():
        module.outputCommands.append('keep nanoaodFlatTable_generatorSmeared_*_*')
    return process


def customiseTrueMuoniumGen(process):
    """Step with GEN: run the true-muonium filter right after the generator, in place of generatorSmeared.

    The signal is added to the event with the smeared vertex, so that the flight path to the beam pipe is correct.
    The vertex smearing runs unscheduled, only for events with an eta. Events that fail the filter are not simulated.
    """
    from GeneratorInterface.TrueMuonium.trueMuoniumFilter_cfi import trueMuoniumFilter

    if not hasattr(process, 'ProductionFilterSequence'):
        raise RuntimeError('customiseTrueMuoniumGen needs a generator fragment with a ProductionFilterSequence')
    process.pgen.remove(process.VertexSmearing)
    process.pgen.remove(process.GenSmeared)
    process.generatorSmeared = trueMuoniumFilter.clone()
    process.ProductionFilterSequence += process.generatorSmeared
    process.ProductionFilterSequence.associate(cms.Task(process.VtxSmeared))
    process.RandomNumberGeneratorService.generatorSmeared = cms.PSet(
        initialSeed = cms.untracked.uint32(13579),
        engineName = cms.untracked.string('MixMaxRng')
    )
    return customiseTrueMuoniumKeep(process)
