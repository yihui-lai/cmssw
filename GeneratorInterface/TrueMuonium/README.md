# GeneratorInterface/TrueMuonium

Signal generator for true muonium (TM), the bound state of μ⁺μ⁻, produced in η → γ TM and dissociated in the
beryllium wall of the beam pipe, TM + Be → μ⁺μ⁻ + Be. The signal is a μ⁺μ⁻ pair with very small opening angle and
invariant mass just above 2m_μ, from a vertex in the beam pipe.

## Physics
Per selected η, `TrueMuoniumFilter` draws:
1. **Initial state.** Only the spin-triplet S states n³S₁ are formed (C parity; ψ(0) = 0 suppresses P waves), with
   probabilities ∝ |ψ_nS(0)|² ∝ 1/n³ [1, 2]. The generator draws 1S, 2S and 3S (3S stands for all n ≥ 3) from the
   parameter `stateProbabilities`; the weight `wStatePhys` gives the physical fractions 0.832 / 0.104 / 0.064.
2. **η → γ TM**, isotropic in the η rest frame. M_n = 2m_μ − α²m_μ/(4n²).
3. **Flight to the beam pipe** along a straight line, with the survival probability exp(−s/(βγcτ_n)) as weight `wSurvival`.
   cτ from the annihilation to e⁺e⁻ and to three photons [1, 3] (cτ(1S) = 0.54 mm).
4. **Transport through the wall** as a Markov chain of all states with n ≤ 8 (m along the TM direction) and a lumped
   state for n > 8: collisions that change the state and ionisation (= breakup) on the Be atom (screened nucleus and
   atomic electrons) in the first Born approximation [4, 5], radiative transitions and annihilation. The breakup
   probability P_break(n, L, βγ), tabulated from the exact solution, is the weight `wBreakup`. The state at breakup and
   the depth are drawn from the exact conditional distribution.
5. **Breakup kinematics** from libraries of unweighted points of the Born cross section, for the state at breakup (1S,
   2S, 2P; the 2S library for n ≥ 3), with an exact ⁹Be recoil.

Events in which no realisation has both muons in the acceptance are rejected; see the parameters.

References: [1] S. J. Brodsky, R. F. Lebed, Phys. Rev. Lett. 102 (2009) 213401;
[2] L. L. Nemenov, Sov. J. Nucl. Phys. 15 (1972) 582;
[3] U. D. Jentschura, G. Soff, V. G. Ivanov, S. G. Karshenboim, Phys. Rev. A 56 (1997) 4483;
[4] L. Afanasyev, A. Tarasov, Phys. At. Nucl. 59 (1996) 2130;
[5] T. Heim, K. Hencken, D. Trautmann, G. Baur, J. Phys. B 33 (2000) 3583.

## Data files
The tables (about 21 MB) are not in the CMSSW source. They are an external data package,
`GeneratorInterface-TrueMuonium`, found through `edm::FileInPath` in `GeneratorInterface/TrueMuonium/data`. To install
them in a developer area:
```bash
cd $CMSSW_BASE/src
git clone <data repository> GeneratorInterface/TrueMuonium/data
# or, from the archive GeneratorInterface-TrueMuonium.tar.gz:
#   mkdir -p GeneratorInterface/TrueMuonium/data
#   tar xzf GeneratorInterface-TrueMuonium.tar.gz --strip-components=1 -C GeneratorInterface/TrueMuonium/data
(cd GeneratorInterface/TrueMuonium/data && md5sum -c MANIFEST.md5)
```
Without them the module stops with a message that points here.

## Parameters
`trueMuoniumFilter_cfi` is generated from `fillDescriptions`; `edmPluginHelp -p TrueMuoniumFilter` prints all
parameters.

| Parameter | Default | Meaning |
|---|---|---|
| `src` | `VtxSmeared` | HepMC event with the smeared vertex |
| `unsmearedSrc` | `generator:unsmeared` | HepMC event of the generator; used to reject events without an η before `src` is read |
| `etaPtMin`, `etaAbsYMax` | 9 GeV, 2.5 | η candidates: pT > min, \|y\| < max; one is chosen at random |
| `muonPtMin`, `muonAbsEtaMax` | 4 GeV, 2.4 | both muons: pT > min, \|η\| < max |
| `nTry` | 10 | realisations per η; one of the k accepted is kept with the weight k/nTry |
| `stateProbabilities` | 0.70, 0.20, 0.10 | generation probabilities of 1S, 2S, 3S |
| `transportTable`, `breakupLibraries` | files in `GeneratorInterface/TrueMuonium/data` | data files |
| `beamPipe` | r = 21.7–22.5 mm, \|z\| < 1902 mm, centred | beryllium section; must agree with the simulated geometry (Run 3: `BeamTube1`) |

Random numbers come from the `RandomNumberGeneratorService` with the module label (`generatorSmeared`).

## How to run
Example for 2024 conditions. `--customise` puts the filter in place of `generatorSmeared`, after the generator; events
without signal are not simulated. The default η threshold, pT > 9 GeV, covers the η range of the true-muonium search
with Run 3 data, whose signal samples were made as pT > 10 GeV plus a separate 9–10 GeV sample.
```bash
cmsDriver.py GeneratorInterface/TrueMuonium/python/EtaToGammaTrueMuonium_SoftQCD_CP5_13p6TeV_cfi.py \
  --python_filename step1_gensim_cfg.py --fileout file:step1.root --eventcontent RAWSIM --datatier GEN-SIM \
  --step GEN,SIM --beamspot DBrealistic --conditions 140X_mcRun3_2024_realistic_v26 --era Run3_2024 \
  --geometry DB:Extended --mc -n 100000 --nThreads 1 \
  --customise GeneratorInterface/TrueMuonium/customiseTrueMuonium.customiseTrueMuoniumGen
```
`-n` counts Pythia events. About 3 × 10⁻⁴ of them pass the filter (with `nTry` = 10), so 10⁵ events give about
30 signal events; the GEN step takes 3–6 ms per event, and GEN,SIM of 10⁵ events about 10–15 minutes on one core.
Large samples need many jobs.

The later steps are the standard ones; only the truth table has to be kept:
```bash
cmsDriver.py step2 --filein file:step1.root --fileout file:step2.root --eventcontent PREMIXRAW \
  --datatier GEN-SIM-RAW --step DIGI,DATAMIX,L1,DIGI2RAW,HLT:2024v14 --procModifiers premix_stage2 --datamix PreMix \
  --pileup_input <2024 premix library> --conditions 140X_mcRun3_2024_realistic_v26 --era Run3_2024 \
  --geometry DB:Extended --mc -n -1 --customise GeneratorInterface/TrueMuonium/customiseTrueMuonium.customiseTrueMuoniumKeep
cmsDriver.py step3 --filein file:step2.root --fileout file:step3.root --eventcontent AODSIM --datatier AODSIM \
  --step RAW2DIGI,L1Reco,RECO,RECOSIM --procModifiers premix_stage2 --conditions 140X_mcRun3_2024_realistic_v26 \
  --era Run3_2024 --geometry DB:Extended --mc -n -1 \
  --customise GeneratorInterface/TrueMuonium/customiseTrueMuonium.customiseTrueMuoniumKeep
cmsDriver.py step4 --filein file:step3.root --fileout file:step4.root --eventcontent MINIAODSIM --datatier MINIAODSIM \
  --step PAT --conditions 140X_mcRun3_2024_realistic_v26 --era Run3_2024 --geometry DB:Extended --mc -n -1 \
  --customise GeneratorInterface/TrueMuonium/customiseTrueMuonium.customiseTrueMuoniumKeep
```

## Output
- The HepMC event (label `generatorSmeared`): the selected η keeps status 2 and decays to one photon; the μ⁺ and μ⁻
  (status 1) come from a vertex in the beam pipe without an incoming particle. The TM and the ⁹Be recoil are only in the
  table.
- `nanoaod::FlatTable` `generatorSmeared:TMSig`, one row per event (lengths in cm, momenta in GeV):

| Columns | Meaning |
|---|---|
| `etaE, etaPx, etaPy, etaPz, etaM, etaPt, etaY, etaVx, etaVy, etaVz` | η four-vector, mass, decay vertex |
| `etaBarcode, etaStatusIn, etaMomPdg, etaGMomPdg, nEtaCand` | HepMC barcode and status of the η, PDG ids of mother and grandmother; number of η candidates |
| `n, qState, fPhys` | initial state nS (3: n ≥ 3), its generation probability, its physical fraction |
| `gE…gPz, tmE…tmPz, tmM, cosGammaRest` | photon and TM four-vectors, TM mass, cos θ of the photon in the η rest frame |
| `sIn, Lpipe, depth` | flight path to the wall, path length in the wall, path in the wall before the breakup |
| `vx, vy, vz, vct, rBreak` | breakup vertex and its distance from the axis of the pipe |
| `nBreak, lBreak, mBreak, nColl, nTries` | state at breakup (nBreak = 9, lBreak = −1: n > 8); collisions in the wall; histories drawn |
| `muPE…muPPz, muME…muMPz, recE…recPz` | μ⁺, μ⁻ and ⁹Be recoil four-vectors |
| `Q, qL, qT` | m(μμ) − 2m_μ; longitudinal and transverse momentum transfer |
| `libRow, nKin` | row of the kinematics library; it is used in units of the Bohr momentum of nKin |
| `nTry, kPass, dp4Eta, dp4Breakup` | realisations, accepted realisations, largest four-momentum violations |
| `wPP, wSel, wOversample, wSurvival, wBreakup, wStatePhys` | weights: generator, number of η candidates, kPass/nTry, survival, breakup, physical state fractions |
| `wTotGen` | wPP · wSel · wOversample · wSurvival · wBreakup (not including `wStatePhys`) |

- `GenFilterInfo` (label `generatorSmeared`) in each luminosity block, with the generated and accepted events.

**Normalisation.** The expected number of signal events is
ℒ · σ_gen · B(η → γ TM) · Σ(wTotGen · wStatePhys) / N_gen, with σ_gen the soft-QCD cross section of the generator and
N_gen the number of generated events (`GenFilterInfo`). B(η → γ TM) ≈ 5 × 10⁻¹⁰ [1] is not included.

## Limitations
- Formation of the TM (the branching fraction) is not included; only S states are formed.
- Only one material and shape: a beryllium cylinder.
- The incoming TM keeps the mass of its initial state; earlier momentum transfers in the wall are neglected. The
  breakups from n ≥ 3 use the 2S library (kinematic differences far below the detector resolution).
- The P_break table covers L = 0.1–20 mm and βγ = 3–3000. Values outside are clamped.
- Only η → γ TM; other sources (e.g. ω → π⁰ TM, η′ → γ TM) are not included.
- HepMC2 input and output only (as `generatorSmeared` in the GEN step).

## Tests
`scram b runtests` (with the data files installed): unit tests of the physics, and a short cmsRun job with an η
particle gun with one and four threads, checked by `test/checkTrueMuoniumFilter.py`.
