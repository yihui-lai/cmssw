// Generator filter for eta -> gamma TM with the breakup TM -> mu+ mu- in the beam pipe (TM: true muonium, the mu+ mu- atom).
//
// The module reads a complete event with a smeared vertex, selects one eta, replaces its decay by eta -> gamma TM, and adds
// the mu+ and mu- of the breakup at a displaced vertex in the beam-pipe wall. Events without an eta, or without muons in the
// acceptance, are rejected. The module is meant to run in place of the generatorSmeared producer, so that genParticles and
// the simulation read its output; see python/customiseTrueMuonium.py.
//
// For each selected eta, nTry independent realisations are drawn. If k > 0 of them pass the muon cuts, one of the k is
// chosen at random and the event gets the weight k / nTry. This is unbiased for any distribution.
//
// Products: the HepMC event, a table "TMSig" with one row of generator truth and weights, and GenFilterInfo for the
// luminosity block. See README.md for the physics and for the normalisation.

#include <algorithm>
#include <cmath>
#include <functional>
#include <memory>
#include <string>
#include <vector>

#include "CLHEP/Random/RandomEngine.h"
#include "DataFormats/NanoAOD/interface/FlatTable.h"
#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/LuminosityBlock.h"
#include "FWCore/Framework/interface/MakerMacros.h"
#include "FWCore/Framework/interface/one/EDFilter.h"
#include "FWCore/MessageLogger/interface/MessageLogger.h"
#include "FWCore/ParameterSet/interface/ConfigurationDescriptions.h"
#include "FWCore/ParameterSet/interface/FileInPath.h"
#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "FWCore/ParameterSet/interface/ParameterSetDescription.h"
#include "FWCore/ServiceRegistry/interface/Service.h"
#include "FWCore/Utilities/interface/Exception.h"
#include "FWCore/Utilities/interface/RandomNumberGenerator.h"
#include "GeneratorInterface/TrueMuonium/interface/TrueMuoniumPhysics.h"
#include "HepMC/GenEvent.h"
#include "HepMC/GenParticle.h"
#include "HepMC/GenVertex.h"
#include "HepMC/Units.h"
#include "SimDataFormats/GeneratorProducts/interface/GenFilterInfo.h"
#include "SimDataFormats/GeneratorProducts/interface/HepMCProduct.h"

class TrueMuoniumFilter : public edm::one::EDFilter<edm::one::WatchLuminosityBlocks, edm::EndLuminosityBlockProducer> {
public:
  explicit TrueMuoniumFilter(const edm::ParameterSet&);
  static void fillDescriptions(edm::ConfigurationDescriptions&);

private:
  void beginLuminosityBlock(const edm::LuminosityBlock&, const edm::EventSetup&) override { lumi_ = LumiCounts(); }
  void endLuminosityBlock(const edm::LuminosityBlock&, const edm::EventSetup&) override {}
  void endLuminosityBlockProduce(edm::LuminosityBlock&, const edm::EventSetup&) override;
  bool filter(edm::Event&, const edm::EventSetup&) override;
  void endJob() override;

  struct WeightSum {
    unsigned int nPositive = 0, nNegative = 0;
    double positive = 0, negative = 0;
    void add(double weight) {
      ++(weight >= 0 ? nPositive : nNegative);
      (weight >= 0 ? positive : negative) += weight;
    }
  };
  struct LumiCounts {
    WeightSum passed, total;
  };
  struct JobCounts {
    unsigned long long events = 0, withEta = 0, passed = 0, realisations = 0, missedWall = 0, notTransported = 0,
                       notPhysical = 0;
  };

  bool inAcceptance(const truemuonium::P4& muon) const;
  std::unique_ptr<HepMC::GenEvent> embed(const HepMC::GenEvent&,
                                         const HepMC::GenParticle& eta,
                                         const truemuonium::Realisation&) const;

  const edm::EDGetTokenT<edm::HepMCProduct> token_, unsmearedToken_;
  const double etaPtMin_, etaAbsYMax_, muonPtMin_, muonAbsEtaMax_;
  const int nTry_;
  const truemuonium::Generator generator_;
  const edm::Service<edm::RandomNumberGenerator> rng_;
  LumiCounts lumi_;
  JobCounts job_;
};

namespace {
  constexpr int kEta = 221;

  double rapidity(const HepMC::FourVector& p) { return 0.5 * std::log((p.e() + p.pz()) / (p.e() - p.pz())); }

  HepMC::FourVector fourVector(const truemuonium::P4& p) { return HepMC::FourVector(p[1], p[2], p[3], p[0]); }

  truemuonium::Wall makeWall(const edm::ParameterSet& cfg) {
    truemuonium::Wall wall;
    wall.rInner = cfg.getParameter<double>("rInner");
    wall.rOuter = cfg.getParameter<double>("rOuter");
    wall.zHalf = cfg.getParameter<double>("halfLength");
    wall.x = cfg.getParameter<double>("centreX");
    wall.y = cfg.getParameter<double>("centreY");
    if (wall.rInner <= 0 || wall.rOuter <= wall.rInner || wall.zHalf <= 0)
      throw cms::Exception("Configuration") << "TrueMuoniumFilter: bad dimensions of the beam pipe";
    return wall;
  }

  std::string findFile(const std::string& name) {
    try {
      return edm::FileInPath(name).fullPath();
    } catch (cms::Exception& e) {
      throw cms::Exception("FileInPathError")
          << "TrueMuoniumFilter: the data file '" << name << "' was not found.\n"
          << "The tables of this package are external data and are not part of the CMSSW source code. Install them in\n"
          << "$CMSSW_BASE/src/GeneratorInterface/TrueMuonium/data as described in "
             "GeneratorInterface/TrueMuonium/README.md.";
    }
  }

  std::vector<std::string> findFiles(std::vector<std::string> names) {
    std::transform(names.begin(), names.end(), names.begin(), findFile);
    return names;
  }

  // delete an outgoing particle of the vertex parent together with everything that descends from it
  void removeDecay(HepMC::GenEvent& event, HepMC::GenVertex& parent, HepMC::GenParticle* particle) {
    parent.remove_particle(particle);
    if (HepMC::GenVertex* end = particle->end_vertex()) {
      if (end->particles_in_size() != 1)
        throw cms::Exception("LogicError") << "TrueMuoniumFilter: a descendant of the eta has another parent";
      end->remove_particle(particle);
      const std::vector<HepMC::GenParticle*> daughters(end->particles_out_const_begin(),
                                                       end->particles_out_const_end());
      for (auto* daughter : daughters)
        removeDecay(event, *end, daughter);
      event.remove_vertex(end);
      delete end;
    }
    delete particle;
  }
}  // namespace

TrueMuoniumFilter::TrueMuoniumFilter(const edm::ParameterSet& cfg)
    : token_(consumes(cfg.getParameter<edm::InputTag>("src"))),
      unsmearedToken_(consumes(cfg.getParameter<edm::InputTag>("unsmearedSrc"))),
      etaPtMin_(cfg.getParameter<double>("etaPtMin")),
      etaAbsYMax_(cfg.getParameter<double>("etaAbsYMax")),
      muonPtMin_(cfg.getParameter<double>("muonPtMin")),
      muonAbsEtaMax_(cfg.getParameter<double>("muonAbsEtaMax")),
      nTry_(cfg.getParameter<int>("nTry")),
      generator_(makeWall(cfg.getParameter<edm::ParameterSet>("beamPipe")),
                 cfg.getParameter<std::vector<double>>("stateProbabilities"),
                 findFile(cfg.getParameter<std::string>("transportTable")),
                 findFiles(cfg.getParameter<std::vector<std::string>>("breakupLibraries"))) {
  if (nTry_ < 1)
    throw cms::Exception("Configuration") << "TrueMuoniumFilter: nTry must be at least 1";
  produces<edm::HepMCProduct>();
  produces<nanoaod::FlatTable>("TMSig");
  produces<GenFilterInfo, edm::Transition::EndLuminosityBlock>();
}

void TrueMuoniumFilter::fillDescriptions(edm::ConfigurationDescriptions& descriptions) {
  edm::ParameterSetDescription desc;
  desc.add<edm::InputTag>("src", edm::InputTag("VtxSmeared"))->setComment("HepMC event with the smeared vertex");
  desc.add<edm::InputTag>("unsmearedSrc", edm::InputTag("generator", "unsmeared"))
      ->setComment(
          "HepMC event of the generator. It is used to reject events without an eta before src is read, so that "
          "the vertex smearing can run unscheduled");
  desc.add<double>("etaPtMin", 10.)->setComment("minimum pT of the eta [GeV]");
  desc.add<double>("etaAbsYMax", 2.5)->setComment("maximum |rapidity| of the eta");
  desc.add<double>("muonPtMin", 4.)->setComment("minimum pT of both muons [GeV]");
  desc.add<double>("muonAbsEtaMax", 2.4)->setComment("maximum |pseudorapidity| of both muons");
  desc.add<int>("nTry", 10)->setComment("realisations of eta -> gamma TM -> mu+ mu- per selected eta");
  desc.add<std::vector<double>>("stateProbabilities", {0.70, 0.20, 0.10})
      ->setComment(
          "probabilities to generate the initial states 1S, 2S, 3S (3S stands for all n >= 3). The column "
          "wStatePhys of the output table is the weight to the physical fractions ~ 1/n^3");
  desc.add<std::string>("transportTable", "GeneratorInterface/TrueMuonium/data/tm_transport_v2.txt")
      ->setComment("cross sections, decay rates and breakup probabilities in beryllium (edm::FileInPath)");
  desc.add<std::vector<std::string>>("breakupLibraries",
                                     {"GeneratorInterface/TrueMuonium/data/born_library_n1.f32",
                                      "GeneratorInterface/TrueMuonium/data/born_library_2S_v2.f32",
                                      "GeneratorInterface/TrueMuonium/data/born_library_2P1_v2.f32",
                                      "GeneratorInterface/TrueMuonium/data/born_library_2P0_v2.f32"})
      ->setComment("breakup kinematics of 1S, 2S, 2P |m| = 1 and 2P m = 0 (edm::FileInPath)");
  edm::ParameterSetDescription pipe;
  pipe.add<double>("rInner", 21.7)->setComment("inner radius [mm]");
  pipe.add<double>("rOuter", 22.5)->setComment("outer radius [mm]");
  pipe.add<double>("halfLength", 1902.)->setComment("half of the length along z [mm]");
  pipe.add<double>("centreX", 0.)->setComment("x of the axis [mm]");
  pipe.add<double>("centreY", 0.)->setComment("y of the axis [mm]");
  desc.add<edm::ParameterSetDescription>("beamPipe", pipe)
      ->setComment(
          "beryllium section of the beam pipe. It must be the same as in the simulated geometry; the default is "
          "BeamTube1 of Geometry/CMSCommonData/data/beampipe/2021/v1/beampipe.xml (Run 3)");
  descriptions.add("trueMuoniumFilter", desc);
}

bool TrueMuoniumFilter::inAcceptance(const truemuonium::P4& muon) const {
  const double pt = std::hypot(muon[1], muon[2]);
  return pt > muonPtMin_ && std::abs(std::asinh(muon[3] / pt)) < muonAbsEtaMax_;
}

bool TrueMuoniumFilter::filter(edm::Event& event, const edm::EventSetup&) {
  // look for an eta before the smeared event is requested; the margins cover rounding
  const HepMC::GenEvent* unsmeared = event.get(unsmearedToken_).GetEvent();
  if (!unsmeared)
    throw cms::Exception("ProductNotFound") << "TrueMuoniumFilter: empty HepMCProduct";
  const double weight = unsmeared->weights().empty() ? 1. : unsmeared->weights()[0];
  lumi_.total.add(weight);
  ++job_.events;
  if (std::none_of(unsmeared->particles_begin(), unsmeared->particles_end(), [this](const HepMC::GenParticle* p) {
        return p->pdg_id() == kEta && p->momentum().perp() > etaPtMin_ - 0.5 &&
               std::abs(rapidity(p->momentum())) < etaAbsYMax_ + 0.1;
      }))
    return false;

  const HepMC::GenEvent* source = event.get(token_).GetEvent();
  if (!source)
    throw cms::Exception("ProductNotFound") << "TrueMuoniumFilter: empty HepMCProduct";
  if (source->momentum_unit() != HepMC::Units::GEV || source->length_unit() != HepMC::Units::MM)
    throw cms::Exception("LogicError") << "TrueMuoniumFilter: the units of the HepMC event must be GeV and mm";
  std::vector<const HepMC::GenParticle*> candidates;
  for (auto it = source->particles_begin(); it != source->particles_end(); ++it) {
    const auto& p = (*it)->momentum();
    if ((*it)->pdg_id() == kEta && p.perp() > etaPtMin_ && std::abs(rapidity(p)) < etaAbsYMax_)
      candidates.push_back(*it);
  }
  if (candidates.empty())
    return false;
  ++job_.withEta;

  // choose one eta; the weight is the number of candidates
  CLHEP::HepRandomEngine& engine = rng_->getEngine(event.streamID());
  const std::function<double()> flat = [&engine]() { return engine.flat(); };
  const double nCandidates = candidates.size();
  const HepMC::GenParticle& eta = *candidates[std::min(size_t(flat() * nCandidates), candidates.size() - 1)];
  const auto& p = eta.momentum();
  const truemuonium::P4 etaP4{{p.e(), p.px(), p.py(), p.pz()}};
  const double m2 = p.e() * p.e() - p.px() * p.px() - p.py() * p.py() - p.pz() * p.pz();
  const double etaMass = eta.generated_mass() > 0 ? eta.generated_mass() : std::sqrt(std::max(m2, 0.));
  if (std::abs(m2 - etaMass * etaMass) > 1e-6 * std::max(1., p.e() * p.e()))
    throw cms::Exception("LogicError") << "TrueMuoniumFilter: the mass of the eta, " << etaMass
                                       << " GeV, does not agree with its four-vector";
  const HepMC::GenVertex* decayVertex = eta.end_vertex() ? eta.end_vertex() : eta.production_vertex();
  if (!decayVertex)
    throw cms::Exception("LogicError") << "TrueMuoniumFilter: the eta has no vertex";
  const auto& x = decayVertex->position();
  const truemuonium::V3 etaVertex{{x.x(), x.y(), x.z()}};

  // draw the realisations and keep one of those with both muons in the acceptance
  std::vector<truemuonium::Realisation> passing;
  for (int i = 0; i < nTry_; ++i) {
    auto r = generator_.generate(etaP4, etaMass, etaVertex, x.t(), flat);
    ++job_.realisations;
    if (!r.hitsWall)
      ++job_.missedWall;
    else if (!r.transported)
      ++job_.notTransported;
    else if (!r.physical)
      ++job_.notPhysical;
    else if (inAcceptance(r.products.muPlus) && inAcceptance(r.products.muMinus))
      passing.push_back(r);
  }
  if (passing.empty())
    return false;
  const int nPassing = passing.size();
  const truemuonium::Realisation& tm = passing[std::min(int(flat() * nPassing), nPassing - 1)];
  const double oversampling = double(nPassing) / nTry_;

  double deltaP4 = 0;
  for (int i = 0; i < 4; ++i)
    deltaP4 = std::max(deltaP4, std::abs(etaP4[i] - tm.gamma[i] - tm.tm[i]));
  if (deltaP4 > 1e-9 * std::max(1., etaP4[0]) || tm.products.maxDeltaP4 > 1e-8 * std::max(1., tm.tm[0]))
    throw cms::Exception("LogicError") << "TrueMuoniumFilter: four-momentum is not conserved: " << deltaP4
                                       << " GeV in the decay, " << tm.products.maxDeltaP4 << " GeV in the breakup";

  event.put(std::make_unique<edm::HepMCProduct>(embed(*source, eta, tm).release()));

  // generator truth; lengths in cm, energies and momenta in GeV
  int motherId = 0, grandmotherId = 0;
  if (const HepMC::GenVertex* v = eta.production_vertex(); v && v->particles_in_size() > 0) {
    const HepMC::GenParticle* mother = *v->particles_in_const_begin();
    motherId = mother->pdg_id();
    if (const HepMC::GenVertex* w = mother->production_vertex(); w && w->particles_in_size() > 0)
      grandmotherId = (*w->particles_in_const_begin())->pdg_id();
  }
  auto table = std::make_unique<nanoaod::FlatTable>(1, "TMSig", true);
  auto addInt = [&table](const std::string& name, int value, const std::string& doc) {
    table->addColumnValue<int>(name, value, doc);
  };
  auto addDouble = [&table](const std::string& name, double value, const std::string& doc) {
    table->addColumnValue<double>(name, value, doc);
  };
  auto addP4 = [&addDouble](const std::string& name, const truemuonium::P4& v, const std::string& doc) {
    addDouble(name + "E", v[0], doc + ", E [GeV]");
    addDouble(name + "Px", v[1], doc + ", px [GeV]");
    addDouble(name + "Py", v[2], doc + ", py [GeV]");
    addDouble(name + "Pz", v[3], doc + ", pz [GeV]");
  };
  const auto& wall = generator_.wall();
  addInt("etaBarcode", eta.barcode(), "HepMC barcode of the selected eta");
  addInt("etaStatusIn", eta.status(), "status of the eta in the input event");
  addInt("etaMomPdg", motherId, "PDG id of the mother of the eta");
  addInt("etaGMomPdg", grandmotherId, "PDG id of the grandmother of the eta");
  addP4("eta", etaP4, "eta");
  addDouble("etaM", etaMass, "mass of the eta [GeV]");
  addDouble("etaPt", p.perp(), "pT of the eta [GeV]");
  addDouble("etaY", rapidity(p), "rapidity of the eta");
  addDouble("etaVx", etaVertex[0] / 10, "decay vertex of the eta, x [cm]");
  addDouble("etaVy", etaVertex[1] / 10, "decay vertex of the eta, y [cm]");
  addDouble("etaVz", etaVertex[2] / 10, "decay vertex of the eta, z [cm]");
  addInt("nEtaCand", candidates.size(), "number of eta candidates in the event");
  addInt("n", tm.n, "n of the initial state nS; 3 stands for all n >= 3");
  addDouble("qState", tm.proposal, "generation probability of the initial state");
  addDouble("fPhys", tm.physicalFraction, "physical fraction of the initial state, ~ 1/n^3");
  addP4("g", tm.gamma, "photon of eta -> gamma TM");
  addP4("tm", tm.tm, "TM");
  addDouble("tmM", truemuonium::mass(tm.n), "mass of the TM [GeV]");
  addDouble("cosGammaRest", tm.cosThetaGamma, "cos(theta) of the photon in the rest frame of the eta");
  addDouble("sIn", tm.sIn / 10, "flight path of the TM to the beam pipe [cm]");
  addDouble("Lpipe", tm.pathLength / 10, "path length through the wall of the beam pipe [cm]");
  addDouble("depth", tm.depth / 10, "path length in the wall before the breakup [cm]");
  addDouble("vx", tm.vertex[0] / 10, "breakup vertex, x [cm]");
  addDouble("vy", tm.vertex[1] / 10, "breakup vertex, y [cm]");
  addDouble("vz", tm.vertex[2] / 10, "breakup vertex, z [cm]");
  addDouble("vct", tm.ct / 10, "breakup vertex, c*t [cm]");
  addDouble("rBreak",
            std::hypot(tm.vertex[0] - wall.x, tm.vertex[1] - wall.y) / 10,
            "distance of the breakup vertex from the axis of the beam pipe [cm]");
  addInt("nBreak", tm.breakupState.n, "n of the state at breakup; 9 stands for all n > 8");
  addInt("lBreak", tm.breakupState.l, "l of the state at breakup; -1 for n > 8");
  addInt("mBreak", tm.breakupState.m, "m of the state at breakup, along the direction of the TM");
  addInt("nColl", tm.nColl, "collisions in the wall, including the breakup");
  addInt("nTries", tm.nHistories, "histories drawn to find one with a breakup");
  addP4("muP", tm.products.muPlus, "mu+");
  addP4("muM", tm.products.muMinus, "mu-");
  addP4("rec", tm.products.recoil, "recoiling 9Be nucleus");
  addDouble("Q", tm.products.q, "m(mu+ mu-) - 2 m(mu) [GeV]");
  addDouble("qL", tm.products.qL, "longitudinal momentum transfer to the nucleus [GeV]");
  addDouble("qT",
            std::sqrt(tm.products.qT[0] * tm.products.qT[0] + tm.products.qT[1] * tm.products.qT[1] +
                      tm.products.qT[2] * tm.products.qT[2]),
            "transverse momentum transfer to the nucleus [GeV]");
  addInt("libRow", tm.libraryRow, "row of the library of breakup kinematics");
  addInt("nKin", tm.nKinematics, "the library is used in units of the Bohr momentum of this n");
  addInt("nTry", nTry_, "realisations per eta");
  addInt("kPass", nPassing, "realisations with both muons in the acceptance");
  addDouble("dp4Eta", deltaP4, "largest four-momentum violation in eta -> gamma TM [GeV]");
  addDouble("dp4Breakup", tm.products.maxDeltaP4, "largest four-momentum violation in the breakup [GeV]");
  addDouble("wPP", weight, "weight of the input event");
  addDouble("wSel", nCandidates, "weight for the choice of one eta candidate");
  addDouble("wOversample", oversampling, "kPass / nTry");
  addDouble("wSurvival", tm.survival, "probability that the TM reaches the beam pipe");
  addDouble("wBreakup", tm.breakupProbability, "probability of a breakup in the beam pipe");
  addDouble("wStatePhys", tm.physicalFraction / tm.proposal, "fPhys / qState");
  addDouble(
      "wTotGen",
      weight * nCandidates * oversampling * tm.survival * tm.breakupProbability,
      "wPP * wSel * wOversample * wSurvival * wBreakup. Multiply by wStatePhys for the physical mixture of states");
  event.put(std::move(table), "TMSig");

  lumi_.passed.add(weight);
  ++job_.passed;
  return true;
}

std::unique_ptr<HepMC::GenEvent> TrueMuoniumFilter::embed(const HepMC::GenEvent& source,
                                                          const HepMC::GenParticle& eta,
                                                          const truemuonium::Realisation& tm) const {
  auto event = std::make_unique<HepMC::GenEvent>(source);
  HepMC::GenParticle* parent = event->barcode_to_particle(eta.barcode());
  if (!parent || parent->pdg_id() != kEta)
    throw cms::Exception("LogicError") << "TrueMuoniumFilter: the eta was not found in the copy of the event";
  // new barcodes follow those of the input event
  int particleBarcode = 0, vertexBarcode = 0;
  for (auto it = event->particles_begin(); it != event->particles_end(); ++it)
    particleBarcode = std::max(particleBarcode, (*it)->barcode());
  for (auto it = event->vertices_begin(); it != event->vertices_end(); ++it)
    vertexBarcode = std::min(vertexBarcode, (*it)->barcode());

  // replace the decay of the eta
  HepMC::GenVertex* decay = parent->end_vertex();
  if (decay) {
    if (decay->particles_in_size() != 1)
      throw cms::Exception("LogicError") << "TrueMuoniumFilter: the decay vertex of the eta has another parent";
    const std::vector<HepMC::GenParticle*> daughters(decay->particles_out_const_begin(),
                                                     decay->particles_out_const_end());
    for (auto* daughter : daughters)
      removeDecay(*event, *decay, daughter);
  } else {
    decay = new HepMC::GenVertex(parent->production_vertex()->position());
    decay->suggest_barcode(--vertexBarcode);
    event->add_vertex(decay);
    decay->add_particle_in(parent);
  }
  parent->set_status(2);
  auto addParticle = [&particleBarcode](HepMC::GenVertex& vertex, const truemuonium::P4& p4, int pdgId, double mass) {
    auto* particle = new HepMC::GenParticle(fourVector(p4), pdgId, 1);
    particle->set_generated_mass(mass);
    particle->suggest_barcode(++particleBarcode);
    vertex.add_particle_out(particle);
  };
  addParticle(*decay, tm.gamma, 22, 0.);

  // The TM and the nuclear recoil are not added: neither has a PDG id that the simulation knows. The vertex of the muons
  // therefore has no incoming particle.
  auto* vertex = new HepMC::GenVertex(HepMC::FourVector(tm.vertex[0], tm.vertex[1], tm.vertex[2], tm.ct));
  vertex->suggest_barcode(--vertexBarcode);
  event->add_vertex(vertex);
  addParticle(*vertex, tm.products.muPlus, -13, truemuonium::kMuonMass);
  addParticle(*vertex, tm.products.muMinus, 13, truemuonium::kMuonMass);
  return event;
}

void TrueMuoniumFilter::endLuminosityBlockProduce(edm::LuminosityBlock& lumi, const edm::EventSetup&) {
  lumi.put(std::make_unique<GenFilterInfo>(lumi_.passed.nPositive,
                                           lumi_.passed.nNegative,
                                           lumi_.total.nPositive,
                                           lumi_.total.nNegative,
                                           lumi_.passed.positive,
                                           lumi_.passed.negative,
                                           lumi_.total.positive,
                                           lumi_.total.negative));
}

void TrueMuoniumFilter::endJob() {
  edm::LogInfo("TrueMuoniumFilter") << job_.events << " events, " << job_.withEta << " with an eta in the acceptance, "
                                    << job_.passed << " passed. " << job_.realisations << " realisations, "
                                    << job_.missedWall << " missed the beryllium section of the beam pipe.";
  if (job_.notTransported + job_.notPhysical > 0)
    edm::LogWarning("TrueMuoniumFilter") << "realisations were lost: " << job_.notTransported
                                         << " without a breakup after the maximum number of histories, "
                                         << job_.notPhysical
                                         << " without physical breakup kinematics. The result is biased.";
}

DEFINE_FWK_MODULE(TrueMuoniumFilter);
