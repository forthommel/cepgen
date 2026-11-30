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

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <memory>
#include <vector>

#include "CepGen/Core/Exception.h"
#include "CepGen/Event/Event.h"
#include "CepGen/Integration/Integrator.h"
#include "CepGen/Modules/IntegratorFactory.h"
#include "CepGen/Modules/SurvivalFactorFactory.h"
#include "CepGen/Physics/PDG.h"
#include "CepGen/SurvivalFactors/SurvivalFactor.h"

namespace cepgen::survival {
  /// Eikonal survival factor for two-photon exchange between protons, at amplitude level.
  class EikonalSurvivalFactor final : public SurvivalFactor {
  public:
    explicit EikonalSurvivalFactor(const ParametersList& params)
        : SurvivalFactor(params),
          slope_(steer<double>("slope")),
          proton_mass_(PDG::get().mass(PDG::proton)),
          max_transfer_(std::sqrt(2. * std::log(1.e11) / slope_)),
          integrator_(IntegratorFactory::get().build(steer<ParametersList>("integrator"))) {
      if (slope_ <= 0.)
        throw CG_FATAL("SurvivalFactor:eikonal") << "Slope must be positive: " << slope_ << " GeV^-2.";
    }

    static ParametersDescription description() {
      auto desc = SurvivalFactor::description();
      desc.setDescription("Eikonal survival factor for two-photon exchange (Gaussian profile, amplitude level)");
      desc.add("slope", 21.1).setDescription("elastic slope B (GeV^-2); default: 13 TeV, arXiv:2106.14842");
      // adaptive QAG: the fixed-order mode rebuilds its quadrature nodes at every (nested) call
      desc.add("integrator",
               IntegratorFactory::get().describeParameters("gsl",
                                                           ParametersList()
                                                               .set<int>("mode", 2 /* QAG */)
                                                               .set<double>("epsrel", 1.e-3)
                                                               .set<double>("epsabs", 1.e-6)))
          .setDescription("Type of numerical integrator to use for profile integration");
      return desc;
    }

    double operator()(const Event& event) const override {
      const auto& beam1 = event(Particle::Role::OutgoingBeam1).at(0);
      const auto& beam2 = event(Particle::Role::OutgoingBeam2).at(0);
      if (!dissociation_warning_.exchange(true) && (std::fabs(beam1.momentum().mass() - proton_mass_) > 1.e-3 ||
                                                    std::fabs(beam2.momentum().mass() - proton_mass_) > 1.e-3))
        CG_WARNING("SurvivalFactor:eikonal")
            << "Elastic proton emission is assumed, but outgoing beam masses are " << beam1.momentum().mass() << " and "
            << beam2.momentum().mass() << " GeV.";
      // a_i = xi_i m_p, with xi_i = 1 - E_i'/E_i
      const auto scale = [&](const Particle& beam) {
        const auto& mothers = beam.mothers();
        const auto xi =
            mothers.empty() ? 0. : 1. - beam.momentum().energy() / event(*mothers.begin()).momentum().energy();
        return std::max(xi * proton_mass_, MIN_SCALE);
      };
      const auto &p1 = beam1.momentum(), &p2 = beam2.momentum();
      return survivalFactor(std::max(p1.pt(), MIN_SCALE),
                            std::max(p2.pt(), MIN_SCALE),
                            std::fabs(p1.deltaPhi(p2)),
                            scale(beam1),
                            scale(beam2));
    }

  private:
    static constexpr double MIN_SCALE = 1.e-6;  ///< lower bound on pT and photon scales (GeV)
    static constexpr double LAMBDA2 = 0.71;     ///< proton dipole mass squared (GeV^2)
    static constexpr double MU_P = 2.7928473508;
    static constexpr double MIN_RADIUS = 1.e-3;  ///< innermost radius around a photon pole, relative to its scale

    /// Photon factor \f$F(Q^2)/Q^2\f$ at \f$Q^2=q^2+a^2\f$
    double photonFactor(double q, double a) const {
      const auto q2 = q * q + a * a, tau = q2 / (4. * proton_mass_ * proton_mass_);
      return (1. + MU_P * tau) / ((1. + tau) * std::pow(1. + q2 / LAMBDA2, 2) * q2);
    }
    /// \f$\hat\Gamma(k)\f$ (GeV^-2)
    double profileTransform(double k) const { return 2. * M_PI * slope_ * std::exp(-0.5 * slope_ * k * k); }

    double survivalFactor(double q1, double q2, double delta_phi, double a1, double a2) const {
      const std::array<double, 2> v1{q1, 0.}, total{q1 + q2 * std::cos(delta_phi), q2 * std::sin(delta_phi)};
      // Born amplitude without its angular term: also normalises the integrals, so that the absolute tolerance is relative
      const auto scale = q1 * q2 * photonFactor(q1, a1) * photonFactor(q2, a2);
      // T0(p, P-p) convoluted with the profile transform at q1-p
      const auto integrand = [&](const std::array<double, 2>& p) {
        const std::array<double, 2> other{total[0] - p[0], total[1] - p[1]};
        return profileTransform(std::hypot(v1[0] - p[0], v1[1] - p[1])) * (p[0] * other[0] + p[1] * other[1]) *
               photonFactor(std::hypot(p[0], p[1]), a1) * photonFactor(std::hypot(other[0], other[1]), a2) / scale;
      };
      // polar integration (radius in log scale, then angle) around a photon pole, with the weight
      // |p-other|^4/(|p-other|^4+|p-centre|^4) splitting the plane between the two poles
      const auto around = [&](const std::array<double, 2>& centre,
                              const std::array<double, 2>& other,
                              double max_radius) {
        const auto angular = [&](double radius) {
          return integrator_->integrate(
              [&](double phi) {
                const std::array<double, 2> p{centre[0] + radius * std::cos(phi), centre[1] + radius * std::sin(phi)};
                const auto d_other = std::pow(std::hypot(p[0] - other[0], p[1] - other[1]), 4),
                           d_centre = std::pow(radius, 4);
                return d_other / (d_other + d_centre) * integrand(p);
              },
              {0., 2. * M_PI});
        };
        return integrator_->integrate(
            [&](double log_radius) { return std::exp(2. * log_radius) * angular(std::exp(log_radius)); },
            {std::log(MIN_RADIUS * std::min(a1, a2)), std::log(max_radius)});
      };
      // |q1-p| is restricted to max_transfer_ by the profile transform
      const double rescattering =
          (around({0., 0.}, total, q1 + max_transfer_) + around(total, {0., 0.}, q2 + max_transfer_)) /
          std::pow(2. * M_PI, 2);
      return std::pow(1. - rescattering / std::cos(delta_phi), 2);
    }

    const double slope_;
    const double proton_mass_;
    const double max_transfer_;
    const std::unique_ptr<Integrator> integrator_;  ///< nested radial and angular integrations (re-entrant)
    mutable std::atomic<bool> dissociation_warning_{false};
  };
}  // namespace cepgen::survival
using cepgen::survival::EikonalSurvivalFactor;
REGISTER_SURVIVAL_FACTOR("eikonal", EikonalSurvivalFactor);
