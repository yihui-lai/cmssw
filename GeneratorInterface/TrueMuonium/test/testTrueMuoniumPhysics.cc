#define CATCH_CONFIG_MAIN
#include <catch.hpp>

#include <algorithm>
#include <cmath>
#include <random>

#include "FWCore/ParameterSet/interface/FileInPath.h"
#include "FWCore/Utilities/interface/Exception.h"
#include "GeneratorInterface/TrueMuonium/interface/TrueMuoniumPhysics.h"

using namespace truemuonium;

namespace {
  constexpr double kEtaMass = 0.547862;

  std::string dataFile(const std::string& name) {
    return edm::FileInPath("GeneratorInterface/TrueMuonium/data/" + name).fullPath();
  }

  Generator makeGenerator() {
    return Generator(Wall{21.7, 22.5, 1902., 0., 0.},
                     {0.7, 0.2, 0.1},
                     dataFile("tm_transport_v2.txt"),
                     {dataFile("born_library_n1.f32"),
                      dataFile("born_library_2S_v2.f32"),
                      dataFile("born_library_2P1_v2.f32"),
                      dataFile("born_library_2P0_v2.f32")});
  }

  double invariantMass(const P4& a, const P4& b) {
    double p2 = 0;
    for (int i = 1; i < 4; ++i)
      p2 += (a[i] + b[i]) * (a[i] + b[i]);
    return std::sqrt((a[0] + b[0]) * (a[0] + b[0]) - p2);
  }
}  // namespace

TEST_CASE("Properties of true muonium", "[TrueMuonium]") {
  CHECK(2 * kMuonMass - mass(1) == Approx(1.4066e-6).epsilon(1e-3));  // binding energy of 1S [GeV]
  CHECK(cTau(1) == Approx(0.0540).epsilon(1e-3));                     // [cm]
  CHECK(cTau(2) == Approx(8 * cTau(1)));
  const State s = parseState("3D-2");
  CHECK((s.n == 3 && s.l == 2 && s.m == -2));
  const State lumped = parseState("N9+");
  CHECK((lumped.n == 9 && lumped.l == -1));
}

TEST_CASE("Crossing of the beam pipe", "[TrueMuonium]") {
  const Wall wall{21.7, 22.5, 1902., 0., 0.};
  double sIn, sOut;
  REQUIRE(wall.crossing({{0, 0, 0}}, {{1, 0, 0}}, sIn, sOut));
  CHECK(sIn == Approx(21.7));
  CHECK(sOut == Approx(22.5));
  REQUIRE(wall.crossing({{1, 0, 10}}, {{0.6, 0, 0.8}}, sIn, sOut));
  CHECK(sIn == Approx(20.7 / 0.6));
  CHECK(sOut - sIn == Approx(0.8 / 0.6));
  CHECK_FALSE(wall.crossing({{0, 0, 0}}, {{0, 0, 1}}, sIn, sOut));
  CHECK_FALSE(wall.crossing({{22, 0, 0}}, {{1, 0, 0}}, sIn, sOut));
  CHECK_FALSE(wall.crossing({{0, 0, 1900}}, {{0.6, 0, 0.8}}, sIn, sOut));
}

TEST_CASE("Missing data file", "[TrueMuonium]") {
  CHECK_THROWS_AS(Transport("does_not_exist.txt"), cms::Exception);
  CHECK_THROWS_AS(Library("does_not_exist.f32"), cms::Exception);
}

TEST_CASE("Breakup probability", "[TrueMuonium]") {
  // the table against simulated histories
  const Transport transport(dataFile("tm_transport_v2.txt"));
  std::mt19937_64 engine(1);
  std::uniform_real_distribution<double> uniform(0., 1.);
  const std::function<double()> flat = [&]() { return uniform(engine); };
  const int nHistories = 10000;
  for (const std::string state : {"1S", "2S", "3S"}) {
    for (double pathLength : {0.08, 0.3}) {
      int nBreakup = 0;
      Transport::Result result;
      for (int i = 0; i < nHistories; ++i)
        if (transport.sample(transport.index(state), Transport::kTriplet, pathLength, 50., flat, result) ==
            Transport::Outcome::kBreakup)
          ++nBreakup;
      const double p = transport.breakupProbability(state, pathLength, 50.);
      INFO(state << " path length " << pathLength << " cm: table " << p << ", histories "
                 << double(nBreakup) / nHistories);
      CHECK(std::abs(double(nBreakup) / nHistories - p) < 5 * std::sqrt(p * (1 - p) / nHistories) + 1e-3);
    }
  }
}

TEST_CASE("Full realisations", "[TrueMuonium]") {
  const Generator generator = makeGenerator();
  std::mt19937_64 engine(2);
  std::uniform_real_distribution<double> uniform(0., 1.);
  const std::function<double()> flat = [&]() { return uniform(engine); };
  int n[4] = {0, 0, 0, 0};
  double sumWeights = 0, maxDecay = 0, maxBreakup = 0, maxQ = 0, minR = 1e9, maxR = 0;
  const int nEvents = 10000;
  for (int i = 0; i < nEvents; ++i) {
    const double pt = 10 + 60 * flat(), y = 5 * flat() - 2.5, phi = 6.283185 * flat();
    const double mt = std::hypot(kEtaMass, pt);
    const P4 eta{{mt * std::cosh(y), pt * std::cos(phi), pt * std::sin(phi), mt * std::sinh(y)}};
    const Realisation r = generator.generate(eta, kEtaMass, {{0.1, -0.1, 30.}}, 0., flat);
    REQUIRE(r.hitsWall);
    REQUIRE(r.transported);
    REQUIRE(r.physical);
    ++n[r.n];
    sumWeights += r.physicalFraction / r.proposal;
    for (int j = 0; j < 4; ++j)
      maxDecay = std::max(maxDecay, std::abs(eta[j] - r.gamma[j] - r.tm[j]) / eta[0]);
    maxBreakup = std::max(maxBreakup, r.products.maxDeltaP4 / r.tm[0]);
    maxQ =
        std::max(maxQ, std::abs(invariantMass(r.products.muPlus, r.products.muMinus) - 2 * kMuonMass - r.products.q));
    const double radius = std::hypot(r.vertex[0], r.vertex[1]);
    minR = std::min(minR, radius);
    maxR = std::max(maxR, radius);
    REQUIRE((r.survival > 0 && r.survival <= 1 && r.breakupProbability > 0 && r.breakupProbability <= 1));
  }
  CHECK(n[1] == Approx(0.7 * nEvents).epsilon(0.05));
  CHECK(sumWeights / nEvents == Approx(1.).epsilon(0.05));
  CHECK(maxDecay < 1e-12);
  CHECK(maxBreakup < 1e-8);  // the limit of the filter
  CHECK(maxQ < 1e-8);
  CHECK(minR > 21.7 - 1e-9);
  CHECK(maxR < 22.5 + 1e-9);
}
