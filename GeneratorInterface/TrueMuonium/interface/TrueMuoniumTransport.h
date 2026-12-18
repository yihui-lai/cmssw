#ifndef GeneratorInterface_TrueMuonium_TrueMuoniumTransport_h
#define GeneratorInterface_TrueMuonium_TrueMuoniumTransport_h

// Transport of the true-muonium (TM) state through the beryllium wall of the beam pipe.
//
// Continuous-time Markov chain in the path length along the TM direction. The states are all (n, l, m) with n <= 8 (m along
// the TM direction) and one lumped state for n > 8. Competing processes: collisions that change the state, ionisation
// (= breakup), radiative transitions and annihilation (= TM lost). The lumped state breaks up at its first interaction.
//
// All cross sections and rates, and the breakup probability P_break(initial state, path length, beta*gamma), are read from a
// table. A generator uses P_break as an event weight and draws the state at breakup and the depth with sampleConditional().

#include <functional>
#include <map>
#include <string>
#include <vector>

namespace truemuonium {

  class Transport {
  public:
    enum class Outcome { kBreakup, kExit, kLost };
    enum SpinFamily { kTriplet = 0, kSinglet = 1 };

    struct Result {
      int state = -1;      // state at the end of the history
      double depth = 0;    // path length in the wall at the end of the history [cm]
      int nColl = 0;       // number of collisions, including the breakup
      int nHistories = 0;  // histories drawn by sampleConditional
    };

    // read the table; throws cms::Exception if the file is missing or malformed
    explicit Transport(const std::string& fileName);

    int nStates() const { return nStates_; }
    int index(const std::string& stateName) const;
    const std::string& name(int state) const { return names_.at(state); }
    // file name of the breakup-kinematics library that belongs to a state
    const std::string& library(int state) const { return libraries_.at(state); }

    // probability to break up within the path length [cm]: bilinear in the logarithms, clamped to the range of the table
    double breakupProbability(const std::string& initialState, double pathLength, double betaGamma) const;

    // one history without any condition; flat() returns uniform random numbers in (0, 1)
    Outcome sample(int initialState,
                   SpinFamily family,
                   double pathLength,
                   double betaGamma,
                   const std::function<double()>& flat,
                   Result& result) const;

    // one history conditioned on a breakup in the wall (rejection); false if none is found in maxHistories
    bool sampleConditional(int initialState,
                           SpinFamily family,
                           double pathLength,
                           double betaGamma,
                           const std::function<double()>& flat,
                           Result& result,
                           int maxHistories = 100000) const;

  private:
    int nStates_ = 0;
    std::vector<std::string> names_, libraries_;
    double sigmaTotLumped_ = 0;               // total cross section of the lumped state [b]
    std::vector<double> sigmaIon_;            // ionisation cross sections [b]
    std::vector<std::vector<double>> sigma_;  // collision cross sections [initial][final] [b]
    std::vector<std::vector<double>>
        decayRates_[2];  // [family][initial][final] [1/cm] at beta*gamma = 1; last column: lost
    std::vector<double> logPathLength_, logBetaGamma_;
    std::map<std::string, std::vector<std::vector<double>>> breakupProbability_;  // [betaGamma][pathLength]
  };

}  // namespace truemuonium

#endif
