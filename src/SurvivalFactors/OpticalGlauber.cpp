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

#include <gsl/gsl_integration.h>
#include <gsl/gsl_sf_bessel.h>

#include <chrono>
#include <cmath>
#include <fstream>
#include <memory>
#include <mutex>
#include <vector>

#include "CepGen/Core/Exception.h"
#include "CepGen/Event/Event.h"
#include "CepGen/FormFactors/Parameterisation.h"
#include "CepGen/Modules/FormFactorsFactory.h"
#include "CepGen/Modules/SurvivalFactorFactory.h"
#include "CepGen/Physics/Constants.h"
#include "CepGen/Physics/HeavyIon.h"
#include "CepGen/Physics/PDG.h"
#include "CepGen/SurvivalFactors/SurvivalFactor.h"
#include "CepGen/Utils/Limits.h"

namespace cepgen::survival {
  /// Optical Glauber model non-overlap (no hadronic interaction) correction for photon-photon fusion in pA/AA
  ///
  /// Computes, at initialisation, the ratio
  /// \f[ S^2(x_1,x_2)=\frac{\int d^2b_1d^2b_2\,N_1(x_1,b_1)N_2(x_2,b_2)\,P_{\rm no\,inel}(|b_1-b_2|)}
  ///                       {\int d^2b_1N_1(x_1,b_1)\int d^2b_2N_2(x_2,b_2)}, \f]
  /// with \f$P_{\rm no\,inel}(b)=\exp[-\sigma_{\rm NN}^{\rm inel}T_{AB}(b)]\f$ and the nuclear overlap
  /// \f$T_{AB}(b)=\frac{AB}{2\pi}\int k\,dk\,J_0(kb)F_A(k^2)F_B(k^2)\f$ built from the same form factors as the
  /// impact parameter-dependent photon fluxes \f$N(x,b)\propto|\int dk\,k^2F(k^2+q_L^2)/(k^2+q_L^2)J_1(kb)|^2\f$,
  /// \f$q_L=xM\f$. The denominator has no impact parameter cut, so that the factor corrects a momentum-space
  /// calculation (e.g. kT-factorised fluxes) using the same form factors.
  /// \note The factor depends on the photons' longitudinal momentum fractions only: it is averaged over the photons
  ///  transverse momenta, and therefore does not reshape the pair transverse momentum/acoplanarity spectra.
  /// \note Proton beams (pA) use a dipole form factor for both the photon flux and the nucleon profile.
  class OpticalGlauber final : public SurvivalFactor {
  public:
    explicit OpticalGlauber(const ParametersList& params)
        : SurvivalFactor(params),
          sigma_nn_mb_(steer<double>("sigmaNN")),
          ff_params_(steer<ParametersList>("formFactors")),
          proton_lambda2_(steer<double>("protonDipoleScale")),
          num_xi_(steer<int>("numXiPoints")),
          xi_range_(steer<Limits>("xiRange")),
          dump_path_(steer<std::string>("dumpGrid")) {
      if (num_xi_ < 2)
        throw CG_FATAL("OpticalGlauber") << "At least 2 grid points are required per beam, " << num_xi_ << " given.";
      if (!xi_range_.valid() || xi_range_.min() <= 0.)
        throw CG_FATAL("OpticalGlauber") << "Invalid xi range: " << xi_range_ << ".";
    }

    static ParametersDescription description() {
      auto desc = SurvivalFactor::description();
      desc.setDescription("Optical Glauber model non-overlap correction (pA, AA)");
      desc.add("sigmaNN", -1.)
          .setDescription(
              "inelastic nucleon-nucleon cross section, in mb (<=0: sqrt(s_NN)-dependent parameterisation)");
      desc.add("formFactors", FormFactorsFactory::get().describeParameters("WoodsSaxon"))
          .setDescription("nuclear form factors for heavy ion beams (photon flux and nuclear thickness)");
      desc.add("protonDipoleScale", 0.71).setDescription("dipole form factor scale Lambda^2 for proton beams (GeV^2)");
      desc.add("numXiPoints", 64).setDescription("number of grid points per beam in xi = x M R");
      desc.add("xiRange", Limits{1.e-4, 20.}).setDescription("grid range in xi = x M R (clamped outside)");
      desc.add("dumpGrid", std::string{}).setDescription("if set, path to a text file to dump the S^2 grid into");
      return desc;
    }

    /// Inelastic nucleon-nucleon cross section (in mb) as a function of \f$s_{\rm NN}\f$ (in GeV\f$^2\f$)
    /// \note From d'Enterria and Loizides, Ann. Rev. Nucl. Part. Sci. 71 (2021) 315 (arXiv:2011.14909)
    static double sigmaInelNN(double s_nn) { return 28.84 + 0.0458 * std::pow(std::log(s_nn), 2.374); }

    double operator()(const Event& event) const override {
      std::call_once(init_flag_, [this, &event] { initialise(event); });
      double q_plus = 0., q_minus = 0.;
      for (const auto& part : event(Particle::Role::CentralSystem)) {
        const auto& mom = part.momentum();
        q_plus += std::fabs(mom.energy() + mom.pz());
        q_minus += std::fabs(mom.energy() - mom.pz());
      }
      const auto x1 = q_plus / beams_[0].light_cone, x2 = q_minus / beams_[1].light_cone;
      if (x1 <= 0. || x1 >= 1. || x2 <= 0. || x2 >= 1.)
        return 0.;
      return interpolate(x1 * beams_[0].mass * beams_[0].radius, x2 * beams_[1].mass * beams_[1].radius);
    }

  private:
    struct Quadrature {
      std::vector<double> x, w;
      void add(double lo, double hi, size_t num_panels, size_t order = 8) {
        std::unique_ptr<gsl_integration_glfixed_table, void (*)(gsl_integration_glfixed_table*)> table(
            gsl_integration_glfixed_table_alloc(order), gsl_integration_glfixed_table_free);
        const auto step = (hi - lo) / num_panels;
        for (size_t p = 0; p < num_panels; ++p)
          for (size_t i = 0; i < order; ++i) {
            double xi, wi;
            gsl_integration_glfixed_point(lo + p * step, lo + (p + 1) * step, i, &xi, &wi, table.get());
            x.emplace_back(xi);
            w.emplace_back(wi);
          }
      }
    };
    struct Beam {
      bool heavy_ion{false};
      double a{1.}, mass{0.}, radius{0.}, light_cone{0.};  ///< mass number, mass (GeV), radius (GeV^-1), p+/-
      std::unique_ptr<formfac::Parameterisation> ff;       ///< heavy ion form factors
      double b_switch{0.}, b_step{0.};                     ///< tabulated amplitude range (GeV^-1)
      std::vector<double> q_long;                          ///< longitudinal momentum transfer for each xi node
      std::vector<std::vector<double> > amplitudes;        ///< b-space amplitude tables, for each xi node
      std::vector<double> norms;                           ///< integrated flux (no impact parameter cut)
    };

    static constexpr double FM = 1.e-15 / constants::GEVM1_TO_M;  ///< 1 fm in GeV^-1
    static double safeK(int order, double z) {
      if (z > 600.)
        return 0.;
      return order == 0 ? gsl_sf_bessel_K0(z) : gsl_sf_bessel_K1(z);
    }

    /// Nucleus (or nucleon) normalised form factor
    double formFactor(const Beam& beam, double q2) const {
      if (beam.heavy_ion)
        return (*beam.ff)(q2).GE;
      return std::pow(1. + q2 / proton_lambda2_, -2);
    }
    /// Impact parameter-space photon emission amplitude (up to normalisation)
    double amplitude(const Beam& beam, size_t ixi, double b) const {
      const auto q = beam.q_long.at(ixi);
      if (!beam.heavy_ion) {  // analytic dipole: q K1(qb) - c K1(cb) - Lambda^2 b/2 K0(cb), c^2 = q^2+Lambda^2
        if (b <= 0.)
          return 0.;
        const auto c = std::sqrt(q * q + proton_lambda2_);
        return q * safeK(1, q * b) - c * safeK(1, c * b) - 0.5 * proton_lambda2_ * b * safeK(0, c * b);
      }
      if (b >= beam.b_switch)  // outside the charge distribution: point-like amplitude
        return q * safeK(1, q * b);
      const auto& table = beam.amplitudes.at(ixi);
      const auto pos = b / beam.b_step;
      const auto idx = static_cast<size_t>(pos);
      if (idx + 1 >= table.size())
        return table.back();
      const auto frac = pos - idx;
      return (1. - frac) * table[idx] + frac * table[idx + 1];
    }

    void initialise(const Event& event) const {
      const auto start = std::chrono::steady_clock::now();
      const std::array<const Particle*, 2> beam_parts{&event.oneWithRole(Particle::Role::IncomingBeam1),
                                                      &event.oneWithRole(Particle::Role::IncomingBeam2)};
      double e_nn = 0., pz_nn = 0.;
      for (size_t i = 0; i < 2; ++i) {
        auto& beam = beams_[i];
        const auto pdg = beam_parts[i]->integerPdgId();
        beam.heavy_ion = HeavyIon::isHI(pdg);
        if (!beam.heavy_ion && std::abs(pdg) != PDG::proton)
          throw CG_FATAL("OpticalGlauber:initialise") << "Unsupported beam particle: " << pdg << ".";
        const auto hi = beam.heavy_ion ? HeavyIon::fromPdgId(pdg) : HeavyIon::proton();
        beam.a = hi.A;
        beam.mass = hi.mass();
        beam.radius = hi.radius() / constants::GEVM1_TO_M;
        const auto& mom = beam_parts[i]->momentum();
        beam.light_cone = mom.energy() + (i == 0 ? +1. : -1.) * mom.pz();
        e_nn += mom.energy() / beam.a;
        pz_nn += mom.pz() / beam.a;
        if (beam.heavy_ion) {
          auto ff_params = ff_params_;
          ff_params.set<int>("pdgId", static_cast<int>(pdg));
          beam.ff = FormFactorsFactory::get().build(ff_params);
        }
      }
      if (!beams_[0].heavy_ion && !beams_[1].heavy_ion)
        throw CG_FATAL("OpticalGlauber:initialise")
            << "Optical Glauber survival factor requires at least one heavy ion beam.";
      const auto s_nn = e_nn * e_nn - pz_nn * pz_nn;
      sigma_nn_mb_used_ = sigma_nn_mb_ > 0. ? sigma_nn_mb_ : sigmaInelNN(s_nn);
      const auto sigma_nn = sigma_nn_mb_used_ * 1.e9 / constants::GEVM2_TO_PB;  // mb -> GeV^-2

      // grid nodes in xi = x M R (log-spaced)
      xi_nodes_.clear();
      for (int i = 0; i < num_xi_; ++i)
        xi_nodes_.emplace_back(xi_range_.min() * std::pow(xi_range_.max() / xi_range_.min(), i / (num_xi_ - 1.)));

      // nuclear overlap function and no-inelastic interaction probability, on the outer impact parameter nodes
      const auto b_max_overlap = beams_[0].radius + beams_[1].radius + 15. * FM;
      Quadrature b_quad, k_quad;
      b_quad.add(0., b_max_overlap, 40);
      k_quad.add(0., 8., 800);
      std::vector<double> ff_prod(k_quad.x.size());
      for (size_t ik = 0; ik < k_quad.x.size(); ++ik) {
        const auto k2 = k_quad.x[ik] * k_quad.x[ik];
        ff_prod[ik] = k_quad.w[ik] * k_quad.x[ik] * formFactor(beams_[0], k2) * formFactor(beams_[1], k2);
      }
      std::vector<double> one_minus_p(b_quad.x.size());
      for (size_t ib = 0; ib < b_quad.x.size(); ++ib) {
        double t_ab = 0.;
        for (size_t ik = 0; ik < k_quad.x.size(); ++ik)
          t_ab += ff_prod[ik] * gsl_sf_bessel_J0(k_quad.x[ik] * b_quad.x[ib]);
        t_ab = std::max(0., t_ab * beams_[0].a * beams_[1].a / (2. * M_PI));
        one_minus_p[ib] = -std::expm1(-sigma_nn * t_ab);
      }

      // impact parameter-space photon amplitudes, tabulated inside (and around) the nuclei
      for (auto& beam : beams_) {
        beam.q_long.clear();
        for (const auto& xi : xi_nodes_)
          beam.q_long.emplace_back(xi / beam.radius);
        if (!beam.heavy_ion)
          continue;
        const size_t num_b = 400;
        beam.b_switch = beam.radius + 12. * FM;
        beam.b_step = beam.b_switch / (num_b - 1);
        Quadrature kq;
        kq.add(0., 5., 300);
        std::vector<std::vector<double> > bessel(num_b, std::vector<double>(kq.x.size()));
        for (size_t ib = 0; ib < num_b; ++ib)
          for (size_t ik = 0; ik < kq.x.size(); ++ik)
            bessel[ib][ik] = gsl_sf_bessel_J1(kq.x[ik] * ib * beam.b_step);
        beam.amplitudes.assign(xi_nodes_.size(), std::vector<double>(num_b, 0.));
        std::vector<double> integrand(kq.x.size());
        for (size_t ixi = 0; ixi < xi_nodes_.size(); ++ixi) {
          const auto q2 = std::pow(beam.q_long[ixi], 2);
          for (size_t ik = 0; ik < kq.x.size(); ++ik) {
            const auto k2 = kq.x[ik] * kq.x[ik];
            integrand[ik] = kq.w[ik] * k2 * formFactor(beam, k2 + q2) / (k2 + q2);
          }
          for (size_t ib = 0; ib < num_b; ++ib) {
            double amp = 0.;
            for (size_t ik = 0; ik < kq.x.size(); ++ik)
              amp += integrand[ik] * bessel[ib][ik];
            beam.amplitudes[ixi][ib] = amp;
          }
        }
      }

      // inner (photon emission) impact parameter nodes: linear inside the nuclei, logarithmic outside
      const auto b_lin = std::max({beams_[0].b_switch, beams_[1].b_switch, 15. * FM}),
                 b_far = 50. * std::max(beams_[0].radius, beams_[1].radius) / xi_range_.min();
      Quadrature b1_quad, u_quad, phi_dense, phi_sparse;
      b1_quad.add(0., b_lin, 60);
      u_quad.add(std::log(b_lin), std::log(b_far), 3 * static_cast<size_t>(std::log(b_far / b_lin)) + 1);
      for (size_t i = 0; i < u_quad.x.size(); ++i) {  // change of variable u = ln(b)
        const auto b = std::exp(u_quad.x[i]);
        b1_quad.x.emplace_back(b);
        b1_quad.w.emplace_back(u_quad.w[i] * b);
      }
      phi_dense.add(0., M_PI, 8);
      phi_sparse.add(0., M_PI, 2);

      // fluxes normalisation (b-space integral, to be compared with its momentum-space counterpart)
      for (auto& beam : beams_) {
        beam.norms.assign(xi_nodes_.size(), 0.);
        for (size_t ixi = 0; ixi < xi_nodes_.size(); ++ixi) {
          double norm = 0.;
          for (size_t j = 0; j < b1_quad.x.size(); ++j)
            norm += b1_quad.w[j] * b1_quad.x[j] * std::pow(amplitude(beam, ixi, b1_quad.x[j]), 2);
          beam.norms[ixi] = 2. * M_PI * norm;
          if (ixi % 10 == 0) {  // cross-check against Parseval's identity: 2 pi int dk k^3 F^2/(k^2+q^2)^2
            const auto q = beam.q_long[ixi];
            Quadrature lk;
            lk.add(std::log(q * 1.e-4), std::log(100.), 400);
            double norm_k = 0.;
            for (size_t ik = 0; ik < lk.x.size(); ++ik) {
              const auto k = std::exp(lk.x[ik]), k2 = k * k;
              norm_k += lk.w[ik] * k2 * k2 * std::pow(formFactor(beam, k2 + q * q) / (k2 + q * q), 2);
            }
            norm_k *= 2. * M_PI;
            if (std::fabs(beam.norms[ixi] / norm_k - 1.) > 1.e-2)
              CG_WARNING("OpticalGlauber:initialise")
                  << "Impact parameter-space flux normalisation differs from its " << "momentum-space counterpart by "
                  << 100. * (beam.norms[ixi] / norm_k - 1.) << "%% at xi=" << xi_nodes_[ixi] << ".";
          }
        }
      }

      // G2(xi2, b1) = 2 pi int b db (1-P(b)) int dphi N2(xi2, |b1-b|)
      std::vector<std::vector<double> > g2(xi_nodes_.size(), std::vector<double>(b1_quad.x.size(), 0.));
      for (size_t ixi = 0; ixi < xi_nodes_.size(); ++ixi)
        for (size_t j = 0; j < b1_quad.x.size(); ++j) {
          const auto b1 = b1_quad.x[j];
          const auto& phi_quad = b1 < 3. * b_max_overlap ? phi_dense : phi_sparse;
          double sum = 0.;
          for (size_t ib = 0; ib < b_quad.x.size(); ++ib) {
            if (one_minus_p[ib] <= 0.)
              continue;
            const auto b = b_quad.x[ib];
            double phi_int = 0.;
            for (size_t ip = 0; ip < phi_quad.x.size(); ++ip) {
              const auto dist = std::sqrt(std::max(0., b1 * b1 + b * b - 2. * b1 * b * std::cos(phi_quad.x[ip])));
              phi_int += phi_quad.w[ip] * std::pow(amplitude(beams_[1], ixi, dist), 2);
            }
            sum += b_quad.w[ib] * b * one_minus_p[ib] * 2. * phi_int;  // 2: phi in [0, pi] -> [0, 2 pi]
          }
          g2[ixi][j] = 2. * M_PI * sum;
        }

      // S^2(xi1, xi2) = 1 - int d^2b1 N1(b1) G2(b1) / (norm1 norm2)
      s2_grid_.assign(xi_nodes_.size(), std::vector<double>(xi_nodes_.size(), 1.));
      for (size_t i1 = 0; i1 < xi_nodes_.size(); ++i1)
        for (size_t i2 = 0; i2 < xi_nodes_.size(); ++i2) {
          double overlap = 0.;
          for (size_t j = 0; j < b1_quad.x.size(); ++j)
            overlap += b1_quad.w[j] * b1_quad.x[j] * std::pow(amplitude(beams_[0], i1, b1_quad.x[j]), 2) * g2[i2][j];
          s2_grid_[i1][i2] = std::clamp(1. - overlap / (beams_[0].norms[i1] * beams_[1].norms[i2]), 0., 1.);
        }
      log_xi_min_ = std::log(xi_nodes_.front());
      log_xi_step_ = std::log(xi_nodes_.at(1) / xi_nodes_.front());

      if (!dump_path_.empty()) {
        std::ofstream out(dump_path_);
        out << "# optical Glauber S^2 grid, sqrt(s_NN)=" << std::sqrt(s_nn) << " GeV, sigma_NN=" << sigma_nn_mb_used_
            << " mb\n# x1\tx2\tS2\n";
        for (size_t i1 = 0; i1 < xi_nodes_.size(); ++i1)
          for (size_t i2 = 0; i2 < xi_nodes_.size(); ++i2)
            out << xi_nodes_[i1] / beams_[0].mass / beams_[0].radius << "\t"
                << xi_nodes_[i2] / beams_[1].mass / beams_[1].radius << "\t" << s2_grid_[i1][i2] << "\n";
      }
      CG_INFO("OpticalGlauber:initialise")
          << "Optical Glauber survival grid (" << num_xi_ << "x" << num_xi_ << " points) computed in "
          << std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count()
          << " s for sqrt(s_NN)=" << std::sqrt(s_nn) << " GeV, sigma_NN^inel=" << sigma_nn_mb_used_ << " mb.";
    }

    /// Bilinear interpolation in (log xi1, log xi2), clamped at the grid boundaries
    double interpolate(double xi1, double xi2) const {
      auto locate = [this](double xi, size_t& idx, double& frac) {
        const auto pos = std::clamp((std::log(xi) - log_xi_min_) / log_xi_step_, 0., xi_nodes_.size() - 1.);
        idx = std::min(static_cast<size_t>(pos), xi_nodes_.size() - 2);
        frac = pos - idx;
      };
      size_t i1, i2;
      double f1, f2;
      locate(xi1, i1, f1);
      locate(xi2, i2, f2);
      const auto& g = s2_grid_;
      return (1. - f1) * ((1. - f2) * g[i1][i2] + f2 * g[i1][i2 + 1]) +
             f1 * ((1. - f2) * g[i1 + 1][i2] + f2 * g[i1 + 1][i2 + 1]);
    }

    const double sigma_nn_mb_;
    const ParametersList ff_params_;
    const double proton_lambda2_;
    const int num_xi_;
    const Limits xi_range_;
    const std::string dump_path_;

    mutable std::once_flag init_flag_;
    mutable std::array<Beam, 2> beams_;
    mutable double sigma_nn_mb_used_{0.};
    mutable std::vector<double> xi_nodes_;
    mutable std::vector<std::vector<double> > s2_grid_;
    mutable double log_xi_min_{0.};
    mutable double log_xi_step_{1.};
  };
}  // namespace cepgen::survival
using cepgen::survival::OpticalGlauber;
REGISTER_SURVIVAL_FACTOR("OpticalGlauber", OpticalGlauber);
