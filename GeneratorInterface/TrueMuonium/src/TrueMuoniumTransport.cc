#include "GeneratorInterface/TrueMuonium/interface/TrueMuoniumTransport.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <sstream>

#include "FWCore/Utilities/interface/Exception.h"
#include "GeneratorInterface/TrueMuonium/interface/TrueMuoniumPhysics.h"

namespace truemuonium {

  Transport::Transport(const std::string& fileName) {
    std::ifstream in(fileName);
    if (!in)
      throw cms::Exception("FileOpenError") << "cannot open the true-muonium transport table " << fileName;

    auto readAll = [](std::istream& is, auto& values) {
      typename std::decay_t<decltype(values)>::value_type x;
      while (is >> x)
        values.push_back(x);
    };
    auto readLog = [](std::istream& is, std::vector<double>& values) {
      double x;
      while (is >> x)
        values.push_back(std::log(x));
    };

    std::string line;
    while (std::getline(in, line)) {
      if (line.empty() || line[0] == '#')
        continue;
      std::istringstream is(line);
      std::string key;
      is >> key;
      if (key == "NT") {
        is >> nStates_;
        sigma_.assign(nStates_, std::vector<double>(nStates_, 0.));
        for (auto& rates : decayRates_)
          rates.assign(nStates_, std::vector<double>(2 * nStates_ + 1, 0.));
      } else if (key == "NAMES") {
        readAll(is, names_);
      } else if (key == "LIB") {
        readAll(is, libraries_);
      } else if (key == "SIGION") {
        readAll(is, sigmaIon_);
      } else if (key == "SIGTOT_N4") {
        is >> sigmaTotLumped_;
      } else if (key == "SIG") {
        int i = -1;
        is >> i;
        for (auto& x : sigma_.at(i))
          is >> x;
      } else if (key == "DECAY1") {
        std::string family;
        int i = -1;
        is >> family >> i;
        for (auto& x : decayRates_[family == "triplet" ? kTriplet : kSinglet].at(i))
          is >> x;
      } else if (key == "TABLE_L") {
        readLog(is, logPathLength_);
      } else if (key == "TABLE_BG") {
        readLog(is, logBetaGamma_);
      } else if (key == "PBREAK") {
        std::string state;
        unsigned int i = 0;
        is >> state >> i;
        auto& table = breakupProbability_[state];
        if (table.size() <= i)
          table.resize(i + 1);
        readAll(is, table[i]);
      }
    }

    const size_t n = nStates_;
    bool good = n > 0 && names_.size() == n && libraries_.size() == n && sigmaIon_.size() == n && sigmaTotLumped_ > 0 &&
                logPathLength_.size() > 1 && logBetaGamma_.size() > 1 && !breakupProbability_.empty();
    for (const auto& [state, table] : breakupProbability_) {
      good = good && table.size() == logBetaGamma_.size();
      for (const auto& row : table)
        good = good && row.size() == logPathLength_.size();
    }
    if (!good)
      throw cms::Exception("FileReadError") << "malformed true-muonium transport table " << fileName;
  }

  int Transport::index(const std::string& stateName) const {
    const auto it = std::find(names_.begin(), names_.end(), stateName);
    if (it == names_.end())
      throw cms::Exception("LogicError") << "unknown true-muonium state " << stateName;
    return it - names_.begin();
  }

  double Transport::breakupProbability(const std::string& initialState, double pathLength, double betaGamma) const {
    const auto it = breakupProbability_.find(initialState);
    if (it == breakupProbability_.end())
      throw cms::Exception("LogicError") << "no breakup probability for the true-muonium state " << initialState;
    const auto& table = it->second;
    auto locate = [](const std::vector<double>& axis, double x, int& i, double& f) {
      x = std::clamp(x, axis.front(), axis.back());
      i = 0;
      while (i + 2 < int(axis.size()) && x > axis[i + 1])
        ++i;
      f = (x - axis[i]) / (axis[i + 1] - axis[i]);
    };
    int iL, iB;
    double fL, fB;
    locate(logPathLength_, std::log(pathLength), iL, fL);
    locate(logBetaGamma_, std::log(betaGamma), iB, fB);
    return (1 - fB) * ((1 - fL) * table[iB][iL] + fL * table[iB][iL + 1]) +
           fB * ((1 - fL) * table[iB + 1][iL] + fL * table[iB + 1][iL + 1]);
  }

  Transport::Outcome Transport::sample(int initialState,
                                       SpinFamily family,
                                       double pathLength,
                                       double betaGamma,
                                       const std::function<double()>& flat,
                                       Result& result) const {
    constexpr double kPerBarn = kBarn * kBerylliumDensity;  // rate per cm for 1 b
    const int lumped = nStates_ - 1;
    int state = initialState;
    double s = 0;
    result = Result();
    // rates [1/cm]: [0, n) collision to a state, n: ionisation, (n, 2n]: decay to a state, 2n + 1: lost
    std::vector<double> rate(2 * nStates_ + 2);
    for (;;) {
      double total = 0;
      for (int f = 0; f < nStates_; ++f)
        total += (rate[f] = kPerBarn * sigma_[state][f]);
      total += (rate[nStates_] = kPerBarn * (state == lumped ? sigmaTotLumped_ : sigmaIon_[state]));
      const auto& decay = decayRates_[family][state];
      for (int f = 0; f < nStates_; ++f)
        total += (rate[nStates_ + 1 + f] = decay[f] / betaGamma);
      total += (rate[2 * nStates_ + 1] = decay[2 * nStates_] / betaGamma);
      if (state == lumped) {  // breaks up at the first interaction
        total = rate[nStates_];
        std::fill(rate.begin(), rate.end(), 0.);
        rate[nStates_] = total;
      }
      s += -std::log(1 - flat()) / total;
      if (s >= pathLength) {
        result.state = state;
        result.depth = pathLength;
        return Outcome::kExit;
      }
      const double x = flat() * total;
      double sum = 0;
      int k = 0;
      for (; k < int(rate.size()) - 1; ++k) {
        sum += rate[k];
        if (x < sum)
          break;
      }
      if (k < nStates_) {
        state = k;
        ++result.nColl;
      } else if (k == nStates_) {
        ++result.nColl;
        result.state = state;
        result.depth = s;
        return Outcome::kBreakup;
      } else if (k <= 2 * nStates_) {
        state = k - nStates_ - 1;
      } else {
        result.state = state;
        result.depth = s;
        return Outcome::kLost;
      }
    }
  }

  bool Transport::sampleConditional(int initialState,
                                    SpinFamily family,
                                    double pathLength,
                                    double betaGamma,
                                    const std::function<double()>& flat,
                                    Result& result,
                                    int maxHistories) const {
    for (int i = 1; i <= maxHistories; ++i)
      if (sample(initialState, family, pathLength, betaGamma, flat, result) == Outcome::kBreakup) {
        result.nHistories = i;
        return true;
      }
    return false;
  }

}  // namespace truemuonium
