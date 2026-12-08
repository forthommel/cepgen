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
#include "CepGen/FormFactors/Parameterisation.h"
#include "CepGen/Modules/FormFactorsFactory.h"
#include "CepGen/Physics/Constants.h"
#include "CepGen/Physics/HeavyIon.h"

namespace cepgen::formfac {
  /// Woods-Saxon (two-parameter Fermi) nuclear form factor
  /// \note Fourier transform computed analytically for the symmetrised Fermi distribution
  ///  \f$\rho(r)\propto\sinh(R/a)/[\cosh(r/a)+\cosh(R/a)]\f$, which differs from the Woods-Saxon profile
  ///  \f$\rho(r)\propto[1+e^{(r-R)/a}]^{-1}\f$ by terms of order \f$e^{-R/a}\f$ (~1e-5 for lead).
  ///  See D.W.L. Sprung and J. Martorell, J. Phys. A 30 (1997) 6525.
  ///  See also the TGlauberMC compilation of radiuses/surface diffusenesses, arXiv:1408.2549
  /// \note A spin-0 nucleus is assumed (\f$G_M=0\f$).
  class WoodsSaxon final : public Parameterisation {
  public:
    explicit WoodsSaxon(const ParametersList& params)
        : Parameterisation(params),
          hi_(HeavyIon::fromPdgId(pdg_id_)),
          radius_(steer<double>("radius") > 0. ? steer<double>("radius") : defaultRadius(hi_)),
          diffuseness_(steer<double>("diffuseness") > 0. ? steer<double>("diffuseness") : defaultDiffuseness(hi_)),
          c_(radius_ / constants::GEVM1_TO_M),
          pi_a_(M_PI * diffuseness_ / constants::GEVM1_TO_M) {
      if (static_cast<short>(hi_.Z) < static_cast<short>(Element::C))
        throw CG_FATAL("WoodsSaxon") << "Woods-Saxon form factor requested for a light system (" << hi_
                                     << "). Use a dipole/Gaussian modelling instead.";
      if (static_cast<short>(hi_.Z) < static_cast<short>(Element::Al))
        CG_WARNING("WoodsSaxon") << "Woods-Saxon profile is a poor description of light nuclei such as " << hi_
                                 << ". Consider a harmonic-oscillator/Gaussian modelling instead.";
      CG_DEBUG("WoodsSaxon") << "Woods-Saxon form factor built for " << hi_ << " with R=" << radius_ * 1.e15
                             << " fm, a=" << diffuseness_ * 1.e15 << " fm.";
    }

    static ParametersDescription description() {
      auto desc = Parameterisation::description();
      desc.setDescription("Woods-Saxon nuclear form factor");
      desc.addAs<int>("pdgId", HeavyIon::Pb());
      desc.add("radius", -1.).setDescription("half-density radius R, in m (<=0: nucleus-dependent default)");
      desc.add("diffuseness", -1.).setDescription("surface diffuseness a, in m (<=0: nucleus-dependent default)");
      return desc;
    }

    /// Default half-density radius, in fm
    static double defaultRadius(const HeavyIon& hi) {
      switch (hi.Z) {
        case Element::O:
          return 2.608e-15;
        case Element::Al:
          return 3.07e-15;
        case Element::U:
          return 6.81e-15;
        default:
          return hi.radius();  // Cu, Xe, Au, Pb values (or hard-sphere approximation)
      }
    }
    /// Default surface diffuseness, in m
    static double defaultDiffuseness(const HeavyIon& hi) {
      switch (hi.Z) {
        case Element::O:
          return 0.513e-15;
        case Element::Al:
          return 0.519e-15;
        case Element::Cu:
          return 0.5977e-15;
        case Element::Xe:
          return 0.59e-15;
        case Element::Au:
          return 0.535e-15;
        case Element::Pb:
          return 0.546e-15;
        case Element::U:
          return 0.55e-15;
        default:
          return 0.54e-15;
      }
    }

  private:
    void eval() override {
      const auto q = std::sqrt(q2_), qc = q * c_, pqa = q * pi_a_;
      double ge = 1.;
      if (qc > 1.e-4) {
        const auto sinh_term = pqa > 1.e-8 ? pqa / std::sinh(pqa) : 1.,
                   coth_term = pqa > 1.e-8 ? pqa / std::tanh(pqa) : 1.;
        ge = 3. / (qc * (qc * qc + pqa * pqa)) * sinh_term * (coth_term * std::sin(qc) - qc * std::cos(qc));
      } else {  // small-q expansion: 1 - q^2 <r^2>/6, with <r^2> = 3/5 c^2 (1 + 7/3 (pi a/c)^2) / (1 + (pi a/c)^2)
        const auto ratio2 = std::pow(pi_a_ / c_, 2);
        ge = 1. - q2_ * 0.1 * c_ * c_ * (1. + 7. / 3. * ratio2) / (1. + ratio2);
      }
      setGEGM(ge, 0.);
    }

    const HeavyIon hi_;
    const double radius_;       ///< in m
    const double diffuseness_;  ///< in m
    const double c_;            ///< in GeV^-1
    const double pi_a_;         ///< in GeV^-1
  };
}  // namespace cepgen::formfac
using cepgen::formfac::WoodsSaxon;
REGISTER_FORMFACTORS("WoodsSaxon", WoodsSaxon);
