#include "GeneratorInterface/TrueMuonium/interface/TrueMuoniumPhysics.h"

#include <algorithm>
#include <cmath>
#include <fstream>

#include "FWCore/Utilities/interface/Exception.h"

namespace truemuonium {

  namespace {
    constexpr double kPi = 3.14159265358979323846;
    constexpr double kHbarC = 1.973269804e-14;  // GeV cm

    // formation probability ~ |psi_nS(0)|^2 ~ 1/n^3, normalised to 1; the last entry is the sum for n >= 3
    constexpr std::array<double, 3> kPhysicalFraction{{0.8319073725807075, 0.10398842157258843, 0.06410420584670407}};

    double dot(const double* a, const double* b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }

    // boost p from the rest frame of parent (mass m) to the frame in which parent is given
    P4 boostFromRest(const P4& p, const P4& parent, double m) {
      const double g = parent[0] / m;
      const double u[3] = {parent[1] / m, parent[2] / m, parent[3] / m};
      const double d = u[0] * p[1] + u[1] * p[2] + u[2] * p[3];
      P4 r;
      r[0] = g * p[0] + d;
      for (int j = 0; j < 3; ++j)
        r[j + 1] = p[j + 1] + u[j] * (p[0] + d / (g + 1));
      return r;
    }

    P4 boostToRest(const P4& p, const P4& parent, double m) {
      const double g = parent[0] / m;
      const double u[3] = {parent[1] / m, parent[2] / m, parent[3] / m};
      const double d = u[0] * p[1] + u[1] * p[2] + u[2] * p[3];
      P4 r;
      r[0] = g * p[0] - d;
      for (int j = 0; j < 3; ++j)
        r[j + 1] = p[j + 1] + u[j] * (d / (g + 1) - p[0]);
      return r;
    }

    struct Axes {
      V3 x, y, z;
      // right-handed axes with z along the momentum of p
      explicit Axes(const P4& p) {
        const double n = std::sqrt(dot(&p[1], &p[1]));
        z = {{p[1] / n, p[2] / n, p[3] / n}};
        const V3 ref = std::abs(z[0]) < 0.8 ? V3{{1, 0, 0}} : V3{{0, 1, 0}};
        const V3 v{{ref[1] * z[2] - ref[2] * z[1], ref[2] * z[0] - ref[0] * z[2], ref[0] * z[1] - ref[1] * z[0]}};
        const double nv = std::sqrt(dot(v.data(), v.data()));
        x = {{v[0] / nv, v[1] / nv, v[2] / nv}};
        y = {{z[1] * x[2] - z[2] * x[1], z[2] * x[0] - z[0] * x[2], z[0] * x[1] - z[1] * x[0]}};
      }
      V3 toLab(const V3& v) const {
        V3 r;
        for (int j = 0; j < 3; ++j)
          r[j] = v[0] * x[j] + v[1] * y[j] + v[2] * z[j];
        return r;
      }
    };
  }  // namespace

  double bohrMomentum(int n) { return kAlpha * kMuonMass / 2. / n; }

  double mass(int n) { return 2 * kMuonMass - kAlpha * kAlpha * kMuonMass / 4. / (n * n); }

  double cTau(int n) {
    const double widthEE = std::pow(kAlpha, 5) * kMuonMass / (6. * n * n * n);
    const double width3Gamma = 2 * (kPi * kPi - 9) / (9 * kPi) * std::pow(kAlpha, 6) * kMuonMass / (n * n * n);
    return kHbarC / (widthEE + width3Gamma);
  }

  void twoBodyDecay(const P4& parent, double m, double ma, double mb, double cosTheta, double phi, P4& a, P4& b) {
    if (m < ma + mb)
      throw cms::Exception("LogicError") << "two-body decay below threshold: " << m << " < " << ma << " + " << mb;
    const double q = std::sqrt((m - ma - mb) * (m + ma + mb) * (m - ma + mb) * (m + ma - mb)) / (2 * m);
    const double sinTheta = std::sqrt(std::max(0., (1 - cosTheta) * (1 + cosTheta)));
    const double u[3] = {sinTheta * std::cos(phi), sinTheta * std::sin(phi), cosTheta};
    a = boostFromRest(P4{{std::hypot(ma, q), q * u[0], q * u[1], q * u[2]}}, parent, m);
    b = boostFromRest(P4{{std::hypot(mb, q), -q * u[0], -q * u[1], -q * u[2]}}, parent, m);
  }

  bool breakup(const P4& tm, double m, const V3& pStar, const std::array<double, 2>& qT, Breakup& result) {
    constexpr double mt = kBerylliumMass;
    const double p0 = std::sqrt(dot(pStar.data(), pStar.data()));
    if (!(p0 > 0))
      return false;
    const double w = 2 * std::hypot(kMuonMass, p0);  // mass of the pair
    const Axes axes(tm);
    const V3 qt = axes.toLab(V3{{qT[0], qT[1], 0.}});
    const double p = std::sqrt(dot(&tm[1], &tm[1]));
    const double a = tm[0] + mt;
    const double s = m * m + mt * mt + 2 * mt * tm[0], rs = std::sqrt(s);
    if (rs < w + mt)
      return false;
    // longitudinal momentum transfer: the smaller root, in a form without cancellations
    const double qt2 = dot(qt.data(), qt.data());
    const double d = (w - m) * (w + m);
    const double c = a * mt - d / 2;
    const double disc = (rs - w - mt) * (rs + w + mt) * (rs - w + mt) * (rs + w - mt) / 4 - s * qt2;
    if (disc < 0)
      return false;
    const double denominator = c * p + a * std::sqrt(disc);
    if (denominator == 0)
      return false;
    const double ql = (a * a * qt2 + a * mt * d - d * d / 4) / denominator;
    V3 recoil;
    for (int j = 0; j < 3; ++j)
      recoil[j] = qt[j] + ql * axes.z[j];
    const double recoilE = std::sqrt(mt * mt + dot(recoil.data(), recoil.data()));
    const P4 pair{{a - recoilE, tm[1] - recoil[0], tm[2] - recoil[1], tm[3] - recoil[2]}};
    if (pair[0] <= 0 || c + p * ql < 0)
      return false;
    // pair rest frame -> TM rest frame -> laboratory
    const P4 pairInTM = boostToRest(pair, tm, m);
    const V3 rel = axes.toLab(pStar);
    result.muPlus = boostFromRest(boostFromRest(P4{{w / 2, rel[0], rel[1], rel[2]}}, pairInTM, w), tm, m);
    result.muMinus = boostFromRest(boostFromRest(P4{{w / 2, -rel[0], -rel[1], -rel[2]}}, pairInTM, w), tm, m);
    result.recoil = {{recoilE, recoil[0], recoil[1], recoil[2]}};
    result.qT = qt;
    result.qL = ql;
    result.q = w - 2 * kMuonMass;
    result.maxDeltaP4 = 0;
    for (int j = 0; j < 4; ++j) {
      const double in = tm[j] + (j == 0 ? mt : 0.);
      result.maxDeltaP4 =
          std::max(result.maxDeltaP4, std::abs(in - result.muPlus[j] - result.muMinus[j] - result.recoil[j]));
    }
    return true;
  }

  bool Wall::crossing(const V3& origin, const V3& direction, double& sIn, double& sOut) const {
    const double ox = origin[0] - x, oy = origin[1] - y;
    const double a = direction[0] * direction[0] + direction[1] * direction[1];
    if (a <= 0)
      return false;
    const double b = ox * direction[0] + oy * direction[1], c = ox * ox + oy * oy;
    if (c >= rInner * rInner)
      return false;
    auto distance = [&](double r) {
      const double disc = b * b - a * (c - r * r);
      return (-b + std::sqrt(disc)) / a;
    };
    sIn = distance(rInner);
    sOut = distance(rOuter);
    const double zIn = origin[2] + sIn * direction[2], zOut = origin[2] + sOut * direction[2];
    return std::abs(zIn) < zHalf && std::abs(zOut) < zHalf && sOut > sIn && sIn > 0;
  }

  Library::Library(const std::string& fileName) {
    std::ifstream in(fileName, std::ios::binary | std::ios::ate);
    if (!in)
      throw cms::Exception("FileOpenError") << "cannot open the true-muonium breakup library " << fileName;
    const size_t bytes = in.tellg();
    if (bytes == 0 || bytes % (kColumns * sizeof(float)))
      throw cms::Exception("FileReadError") << "wrong size of the true-muonium breakup library " << fileName;
    data_.resize(bytes / sizeof(float));
    in.seekg(0);
    if (!in.read(reinterpret_cast<char*>(data_.data()), bytes))
      throw cms::Exception("FileReadError") << "cannot read the true-muonium breakup library " << fileName;
  }

  State parseState(const std::string& name) {
    State s;
    if (name.size() < 2)
      throw cms::Exception("LogicError") << "bad name of a true-muonium state: '" << name << "'";
    if (name[0] == 'N') {
      s.n = std::stoi(name.substr(1, name.size() - 2));
      return s;
    }
    s.n = name[0] - '0';
    s.l = std::string("SPDFGHIK").find(name[1]);
    if (name.size() > 2)
      s.m = std::stoi(name.substr(2));
    return s;
  }

  Generator::Generator(const Wall& wall,
                       const std::vector<double>& proposal,
                       const std::string& transportFile,
                       const std::vector<std::string>& libraryFiles)
      : wall_(wall), proposal_(proposal), transport_(transportFile) {
    double sum = 0;
    for (double p : proposal_)
      sum += p;
    if (proposal_.size() != kPhysicalFraction.size() || *std::min_element(proposal_.begin(), proposal_.end()) < 0 ||
        std::abs(sum - 1) > 1e-9)
      throw cms::Exception("Configuration")
          << "the probabilities of the initial true-muonium states 1S, 2S, 3S must be "
             "three non-negative numbers with the sum 1";
    for (const auto& file : libraryFiles)
      libraries_.emplace(file.substr(file.find_last_of('/') + 1), Library(file));
    for (int i = 0; i < transport_.nStates(); ++i)
      if (!libraries_.count(transport_.library(i)))
        throw cms::Exception("Configuration") << "the breakup library " << transport_.library(i) << " of the state "
                                              << transport_.name(i) << " is not in the list of libraries";
  }

  Realisation Generator::generate(
      const P4& eta, double etaMass, const V3& vertex, double ct, const std::function<double()>& flat) const {
    Realisation r;
    // initial state
    const double x = flat();
    size_t i = 0;
    for (double sum = proposal_[0]; i + 1 < proposal_.size() && x >= sum; sum += proposal_[i])
      ++i;
    r.n = i + 1;
    r.proposal = proposal_[i];
    r.physicalFraction = kPhysicalFraction[i];
    const double m = mass(r.n);

    // eta -> gamma TM
    r.cosThetaGamma = 2 * flat() - 1;
    const double phi = 2 * kPi * flat();
    twoBodyDecay(eta, etaMass, 0., m, r.cosThetaGamma, phi, r.gamma, r.tm);
    r.gamma[0] = std::sqrt(dot(&r.gamma[1], &r.gamma[1]));  // massless also after rounding

    // flight to the wall
    const double p = std::sqrt(dot(&r.tm[1], &r.tm[1]));
    const V3 direction{{r.tm[1] / p, r.tm[2] / p, r.tm[3] / p}};
    double sOut = 0;
    r.hitsWall = wall_.crossing(vertex, direction, r.sIn, sOut);
    if (!r.hitsWall)
      return r;
    const double betaGamma = p / m;
    r.survival = std::exp(-r.sIn / (betaGamma * cTau(r.n) * 10.));
    r.pathLength = sOut - r.sIn;

    // transport through the wall, conditioned on a breakup (the table uses cm)
    const std::string initial = std::to_string(r.n) + "S";
    r.breakupProbability = transport_.breakupProbability(initial, r.pathLength / 10., betaGamma);
    Transport::Result history;
    r.transported = transport_.sampleConditional(
        transport_.index(initial), Transport::kTriplet, r.pathLength / 10., betaGamma, flat, history);
    if (!r.transported)
      return r;
    r.nColl = history.nColl;
    r.nHistories = history.nHistories;
    r.breakupState = parseState(transport_.name(history.state));
    r.depth = std::min(history.depth * 10., r.pathLength);

    // breakup kinematics; for n > 2 the 2S library is used in units of the n = 2 Bohr momentum
    const Library& library = libraries_.at(transport_.library(history.state));
    r.nKinematics = std::min(r.breakupState.n, 2);
    const double kappa = bohrMomentum(r.nKinematics);
    for (int attempt = 0; attempt < 1000 && !r.physical; ++attempt) {
      r.libraryRow = std::min(size_t(flat() * library.size()), library.size() - 1);
      const double rotation = 2 * kPi * flat();
      const float* row = library.row(r.libraryRow);
      const double c = std::cos(rotation), s = std::sin(rotation);
      const V3 pStar{{kappa * (c * row[0] - s * row[1]), kappa * (s * row[0] + c * row[1]), kappa * row[2]}};
      const std::array<double, 2> qT{{kappa * (c * row[3] - s * row[4]), kappa * (s * row[3] + c * row[4])}};
      r.physical = breakup(r.tm, m, pStar, qT, r.products);
    }
    if (!r.physical)
      return r;

    const double flight = r.sIn + r.depth;
    for (int j = 0; j < 3; ++j)
      r.vertex[j] = vertex[j] + flight * direction[j];
    r.ct = ct + flight * r.tm[0] / p;
    return r;
  }

}  // namespace truemuonium
