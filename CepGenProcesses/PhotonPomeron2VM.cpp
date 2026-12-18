/*
 *  CepGen: a central exclusive processes event generator
 *  Copyright (C) 2026  Laurent Forthomme
 *
 *  This program is free software: you can redistribute it and/or modify
 *  it under the terms of the GNU General Public License as published by
 *  the Free Software Foundation, either version 3 of the License, or
 *  any later version.
 *
 *  This program is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *  GNU General Public License for more details.
 *
 *  You should have received a copy of the GNU General Public License
 *  along with this program.  If not, see <http://www.gnu.org/licenses/>.
 */

#include <cmath>

#include "CepGen/Core/Exception.h"
#include "CepGen/Modules/ProcessFactory.h"
#include "CepGen/PartonFluxes/PartonFlux.h"
#include "CepGen/Physics/Constants.h"
#include "CepGen/Physics/PDG.h"
#include "CepGen/Physics/Utils.h"
#include "CepGen/Process/FactorisedProcess.h"
#include "CepGen/Utils/RandomGenerator.h"

using namespace cepgen;

/// Exclusive vector meson production in photon-pomeron fusion, with a Donnachie-Landshoff pomeron
/// \note For a C=+1 exchange coupled to both valence quarks of a non-relativistic vector meson,
///  \f$ A = 12 i W^2 \beta_0\beta_Q (e/f_V) F_1(t) F_V(t) x^{1-\alpha(t)}\f$, with
///  \f$ (e/f_V)^2 = 3\Gamma_{ee}/(\alpha m_V)\f$. The proton vertex is factorised into the pomeron flux.
class PhotonPomeron2VM final : public cepgen::proc::FactorisedProcess {
public:
  explicit PhotonPomeron2VM(const ParametersList& params)
      : FactorisedProcess(params, spdgids_t{params.get<int>("meson", 443)}),
        gamma_ee_(steer<double>("leptonicWidth")),
        coupling_ratio2_(std::pow(steer<double>("quarkCouplingRatio"), 2)) {}

  proc::ProcessPtr clone() const override { return std::make_unique<PhotonPomeron2VM>(parameters()); }

  static ParametersDescription description() {
    auto desc = FactorisedProcess::description();
    desc.setDescription("γℙ → V");
    desc.add("meson", 443).setDescription("PDG id of the vector meson produced (to be defined in the PDG library)");
    desc.add("leptonicWidth", 5.53e-6).setDescription("meson to e+e- partial width (in GeV)");
    desc.add("quarkCouplingRatio", 1.)
        .setDescription("pomeron coupling to the meson valence quarks, relative to light quarks (beta_Q/beta_0)");
    return desc;
  }

private:
  void prepareFactorisedPhaseSpace() override {
    const auto is_pomeron = [this](PartonSampler::Side side) {
      return partonSampler(side).flux().partonPdgId() == PDG::pomeron;
    };
    const auto is_photon = [this](PartonSampler::Side side) {
      return partonSampler(side).flux().partonPdgId() == PDG::photon;
    };
    if (!partonsKtFactorised())
      throw CG_FATAL("PhotonPomeron2VM:prepare") << "Only defined for kT-factorised fluxes.";
    if (is_photon(PartonSampler::Side::positive) && is_pomeron(PartonSampler::Side::negative))
      pomeron_side_ = PartonSampler::Side::negative;
    else if (is_pomeron(PartonSampler::Side::positive) && is_photon(PartonSampler::Side::negative))
      pomeron_side_ = PartonSampler::Side::positive;
    else
      throw CG_FATAL("PhotonPomeron2VM:prepare") << "One photon and one pomeron flux are required.";
    mass_ = PDG::get().mass(central().at(0));
    vmd_coupling_ = 3. * gamma_ee_ / constants::ALPHA_EM / mass_;
  }

  double computeFactorisedMatrixElement() override {
    const auto pos = pomeron_side_ == PartonSampler::Side::positive;
    const auto &q_pom = pos ? q1() : q2(), &q_pho = pos ? q2() : q1();
    const auto kt2 = q_pom.pt2();
    if (kt2 <= 0.)
      return 0.;
    const auto tpom = utils::kt::q2(pos ? x1() : x2(), kt2, pos ? mA2() : mB2()),
               q2pho = utils::kt::q2(pos ? x2() : x1(), q_pho.pt2(), pos ? mB2() : mA2());
    const auto m2 = mass_ * mass_, off_shellness = m2 + q2pho + tpom;
    const auto propagator = m2 / off_shellness;  // off-shell quark propagator, normalised to the on-shell photon
    // vertex form factor is included in the running coupling, at the internal quark virtuality
    const auto beta2 = coupling_ratio2_ * partonSampler(pomeron_side_).flux().beta2(0.5 * off_shellness);
    // dsigma/d(kt^2) = flux * 4*pi*beta^2*(e/f_V)^2 / kt^2; the flux is itself proportional to kt^2
    const auto mt2 = pc(0).massT2();  // compensates for the 2-to-1 phase space weight
    return mt2 * 4. * M_PI * beta2 * vmd_coupling_ * propagator * propagator / kt2;
  }

  const double gamma_ee_, coupling_ratio2_;
  PartonSampler::Side pomeron_side_{PartonSampler::Side::negative};
  double mass_{0.}, vmd_coupling_{0.};
};
REGISTER_PROCESS("gammapom2vm", PhotonPomeron2VM);
