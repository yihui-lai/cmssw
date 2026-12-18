#ifndef GeneratorInterface_TrueMuonium_TrueMuoniumPhysics_h
#define GeneratorInterface_TrueMuonium_TrueMuoniumPhysics_h

// Physics of eta -> gamma TM, TM + Be -> mu+ mu- + Be, where TM is true muonium, the mu+ mu- atom.
//
// One realisation for a given eta:
//   - the initial state n of the TM (S wave, spin triplet) is drawn from the proposal probabilities;
//   - two-body decay eta -> gamma TM, isotropic in the rest frame of the eta;
//   - straight flight to the cylindrical beryllium wall, with the survival probability as a weight;
//   - transport through the wall (TrueMuoniumTransport.h): breakup probability as a weight, state at breakup and depth drawn
//     from the exact conditional distribution;
//   - breakup kinematics from a library of unweighted points (Born cross section on the Be atom), rotated at random about
//     the TM direction, with the exact recoil of the 9Be target.
//
// Units: GeV; mm for positions and c*t; four-vectors are (E, px, py, pz).

#include <array>
#include <functional>
#include <map>
#include <string>
#include <vector>

#include "GeneratorInterface/TrueMuonium/interface/TrueMuoniumTransport.h"

namespace truemuonium {

  using P4 = std::array<double, 4>;
  using V3 = std::array<double, 3>;

  constexpr double kAlpha = 1. / 137.035999084;
  constexpr double kMuonMass = 0.1056583755;
  constexpr double kBerylliumMass = 8.3928;                             // 9Be nucleus
  constexpr double kBerylliumDensity = 1.848 * 6.02214076e23 / 9.0122;  // atoms / cm^3
  constexpr double kBarn = 1e-24;                                       // cm^2

  // Bohr momentum of the state n
  double bohrMomentum(int n);
  // 2 m_mu minus the binding energy
  double mass(int n);
  // c*tau [cm] of the spin-triplet nS state: annihilation to e+ e- (leading order) and to 3 photons
  double cTau(int n);

  // decay parent(m) -> a(ma) b(mb); a has the direction (cosTheta, phi) in the rest frame of the parent
  void twoBodyDecay(const P4& parent, double m, double ma, double mb, double cosTheta, double phi, P4& a, P4& b);

  struct Breakup {
    P4 muPlus{}, muMinus{}, recoil{};
    V3 qT{};                // transverse momentum transfer to the target, in the laboratory axes
    double qL = 0;          // longitudinal momentum transfer
    double q = 0;           // m(mu mu) - 2 m_mu
    double maxDeltaP4 = 0;  // largest violation of four-momentum conservation
  };
  // TM(tm, mass m) + Be(at rest) -> mu+ mu- Be. pStar is the momentum of the mu+ in the rest frame of the pair and qT the
  // momentum transfer, both in axes with z along the TM. Returns false outside of the physical region.
  bool breakup(const P4& tm, double m, const V3& pStar, const std::array<double, 2>& qT, Breakup& result);

  // cylindrical wall parallel to the z axis [mm]
  struct Wall {
    double rInner = 0, rOuter = 0, zHalf = 0, x = 0, y = 0;
    // path lengths along the unit vector direction at the entry and the exit of the wall; false if the origin is not inside
    // of the cylinder, or if the wall is left or missed at its end
    bool crossing(const V3& origin, const V3& direction, double& sIn, double& sOut) const;
  };

  // unweighted breakup kinematics: rows of p*_x, p*_y, p*_z, qT_x, qT_y in units of the Bohr momentum (32-bit floats)
  class Library {
  public:
    static constexpr int kColumns = 5;
    // throws cms::Exception if the file is missing or has a wrong size
    explicit Library(const std::string& fileName);
    size_t size() const { return data_.size() / kColumns; }
    const float* row(size_t i) const { return &data_[kColumns * i]; }

  private:
    std::vector<float> data_;
  };

  // quantum numbers of a state of the transport table: "1S", "3D-2", or "N9+" for the lumped state (l = -1)
  struct State {
    int n = 0, l = -1, m = 0;
  };
  State parseState(const std::string& name);

  struct Realisation {
    int n = 0;                    // initial state nS
    double proposal = 0;          // its generation probability
    double physicalFraction = 0;  // its physical fraction
    double cosThetaGamma = 0;     // photon direction in the rest frame of the eta
    P4 gamma{}, tm{};
    // flight to the wall, path length in the wall, path in the wall before the breakup [mm]
    double sIn = 0, pathLength = 0, depth = 0;
    double survival = 0, breakupProbability = 0;
    State breakupState;
    int nColl = 0, nHistories = 0;
    int nKinematics = 0;  // the library is used in units of bohrMomentum(nKinematics)
    int libraryRow = -1;
    V3 vertex{};    // breakup vertex [mm]
    double ct = 0;  // breakup time [mm]
    Breakup products;
    bool hitsWall = false, transported = false, physical = false;  // the steps that succeeded
  };

  class Generator {
  public:
    // proposal: generation probabilities of the initial states 1S, 2S, 3S (3S stands for all n >= 3)
    Generator(const Wall& wall,
              const std::vector<double>& proposal,
              const std::string& transportFile,
              const std::vector<std::string>& libraryFiles);

    // eta four-vector and mass, its decay vertex [mm] and time [mm]; flat() returns uniform random numbers in (0, 1)
    Realisation generate(
        const P4& eta, double etaMass, const V3& vertex, double ct, const std::function<double()>& flat) const;

    const Transport& transport() const { return transport_; }
    const Wall& wall() const { return wall_; }

  private:
    Wall wall_;
    std::vector<double> proposal_;
    Transport transport_;
    std::map<std::string, Library> libraries_;  // by file name, as in the transport table
  };

}  // namespace truemuonium

#endif
