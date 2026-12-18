#!/usr/bin/env python3
# Check the output of testTrueMuoniumFilter_cfg.py, or of any GEN step with the true-muonium signal.
import math
import sys

import ROOT
from DataFormats.FWLite import Events, Handle, Lumis

ROOT.PyConfig.IgnoreCommandLineOptions = True
# dictionaries of the products (needed with recent ROOT versions)
ROOT.gInterpreter.Declare('#include "DataFormats/HepMCCandidate/interface/GenParticle.h"\n'
                          '#include "SimDataFormats/GeneratorProducts/interface/GenFilterInfo.h"')


def check(condition, message):
    if not condition:
        sys.exit('FAILED: ' + message)


fileName = sys.argv[1]
table = Handle('nanoaod::FlatTable')
particles = Handle('std::vector<reco::GenParticle>')
nEvents = 0
for event in Events(fileName):
    event.getByLabel('generatorSmeared', 'TMSig', table)
    event.getByLabel('genParticles', particles)
    t = table.product()
    row = {t.columnName(i): t.getAnyValue(0, i) for i in range(t.nColumns())}
    check(t.size() == 1, 'the table must have one row')
    check(0 < row['wSurvival'] <= 1 and 0 < row['wBreakup'] <= 1, 'bad weights')
    # the muons of the table are in genParticles, with a vertex in the wall of the beam pipe
    for pdgId, name in (-13, 'muP'), (13, 'muM'):
        found = [p for p in particles.product()
                 if p.pdgId() == pdgId and p.status() == 1 and p.numberOfMothers() == 0
                 and abs(p.px() - row[name + "Px"]) < 1e-4 * p.energy()
                 and abs(p.py() - row[name + "Py"]) < 1e-4 * p.energy()]
        check(len(found) == 1, '%s is not in genParticles' % name)
        mu = found[0]
        check(mu.pt() > 3.999 and abs(mu.eta()) < 2.401, 'muon outside of the acceptance')
        check(2.1699 < math.hypot(mu.vx(), mu.vy()) < 2.2501, 'muon does not start in the beam pipe')
    # the selected eta decays only to the photon
    etas = [p for p in particles.product()
            if p.pdgId() == 221 and abs(p.px() - row['etaPx']) < 1e-4 * p.energy() and p.numberOfDaughters() == 1]
    check(len(etas) == 1 and etas[0].daughter(0).pdgId() == 22, 'the eta must decay to one photon and the TM')
    nEvents += 1

info = Handle('GenFilterInfo')
tried = passed = 0
for lumi in Lumis(fileName):
    lumi.getByLabel('generatorSmeared', info)
    tried += info.product().numEventsTried()
    passed += info.product().numEventsPassed()
check(nEvents > 0, 'no event passed')
check(passed == nEvents, 'GenFilterInfo has %d passed events, the file %d' % (passed, nEvents))
print('OK: %d of %d events passed' % (nEvents, tried))
