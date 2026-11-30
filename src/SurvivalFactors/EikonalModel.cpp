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

#include <array>
#include <atomic>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <thread>

#include "CepGen/Core/Exception.h"
#include "CepGen/Event/Event.h"
#include "CepGen/Integration/Integrator.h"
#include "CepGen/Modules/IntegratorFactory.h"
#include "CepGen/Modules/SurvivalFactorFactory.h"
#include "CepGen/Physics/PDG.h"
#include "CepGen/SurvivalFactors/SurvivalFactor.h"
#include "CepGen/Utils/GridHandler.h"
#include "CepGen/Utils/Limits.h"
#include "CepGen/Utils/ProgressBar.h"

namespace cepgen::survival {
  /// Eikonal survival factor for two-photon exchange between protons, at amplitude level.
  class EikonalSurvivalFactor final : public SurvivalFactor {
  public:
    explicit EikonalSurvivalFactor(const ParametersList& params)
        : SurvivalFactor(params),
          slope_(steer<double>("slope")),
          proton_mass_(PDG::get().mass(PDG::proton)),
          max_transfer_(std::sqrt(2. * std::log(1.e11) / slope_)),
          integrator_(IntegratorFactory::get().build(steer<ParametersList>("integrator"))),
          grid_(GridType::linear) {
      if (slope_ <= 0.)
        throw CG_FATAL("SurvivalFactor:eikonal") << "Slope must be positive: " << slope_ << " GeV^-2.";
      if (const auto path = steer<std::string>("path"); !path.empty() && std::ifstream(path).good())
        loadGrid(path);
      else {
        computeGrid(steer<ParametersList>("grid"));
        if (!path.empty())
          writeGrid(path);
      }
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
      desc.add("path", std::string{})
          .setDescription("survival factor grid file: loaded if existing, otherwise written once computed");
      auto grid_desc = ParametersDescription();
      grid_desc.add("ptRange", Limits{0.01, 2.}).setDescription("proton pT range (GeV), log-spaced nodes");
      grid_desc.add("xiRange", Limits{1.e-4, 0.1}).setDescription("proton xi range, log-spaced nodes");
      grid_desc.add("numPt", 20).setDescription("number of pT nodes (per proton)");
      grid_desc.add("numAcop", 20)
          .setDescription("number of acoplanarity nodes in [0, 1] (even: avoids the Born zero)");
      grid_desc.add("numXi", 10).setDescription("number of xi nodes (per proton)");
      desc.add("grid", grid_desc).setDescription("steering of the grid computation");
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
      const auto q1 = std::max(p1.pt(), MIN_SCALE), q2 = std::max(p2.pt(), MIN_SCALE),
                 delta_phi = std::fabs(p1.deltaPhi(p2)), a1 = scale(beam1), a2 = scale(beam2);
      std::vector<double> coord{q1, q2, 1. - delta_phi / M_PI, a1 / proton_mass_, a2 / proton_mass_};
      for (size_t i = 0; i < coord.size(); ++i)
        coord[i] = grid_limits_[i].trim(coord[i]);
      return grid_.eval(coord).at(0);
    }

  private:
    static constexpr double MIN_SCALE = 1.e-6;    ///< lower bound on pT and photon scales (GeV)
    static constexpr double LAMBDA2 = 0.71;       ///< proton dipole mass squared (GeV^2)
    static constexpr double MU_P = 2.7928473508;  ///< proton magnetic moment
    static constexpr double MIN_RADIUS = 1.e-3;   ///< innermost radius around a photon pole, relative to its scale

    /// Photon factor \f$F(Q^2)/Q^2\f$ at \f$Q^2=q^2+a^2\f$
    double photonFactor(double q, double a) const {
      const auto q2 = q * q + a * a, tau = q2 / (4. * proton_mass_ * proton_mass_);
      return (1. + MU_P * tau) / ((1. + tau) * std::pow(1. + q2 / LAMBDA2, 2) * q2);
    }
    /// \f$\hat\Gamma(k)\f$ (GeV^-2)
    double profileTransform(double k) const { return 2. * M_PI * slope_ * std::exp(-0.5 * slope_ * k * k); }

    /// Survival factor for given proton transverse momenta \f$q_{1,2}\f$ (GeV), their relative azimuthal angle
    /// \f$\Delta\phi\in[0,\pi]\f$ and photon scales \f$a_{1,2}=\xi_{1,2}m_p\f$ (GeV)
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

    void loadGrid(const std::string& path);         ///< Load the survival factor grid from a file
    void computeGrid(const ParametersList&);        ///< Compute the survival factor grid
    void writeGrid(const std::string& path) const;  ///< Write the survival factor grid to a file

    const double slope_;
    const double proton_mass_;
    const double max_transfer_;
    const std::unique_ptr<Integrator> integrator_;  ///< nested radial and angular integrations (re-entrant)
    GridHandler<5, 1> grid_;                        ///< tabulated survival factor
    std::array<Limits, 5> grid_limits_;
    mutable std::atomic<bool> dissociation_warning_{false};
  };

  //----- grid computation/saving/loading

  void EikonalSurvivalFactor::loadGrid(const std::string& path) {
    std::ifstream file(path);
    std::string line;
    size_t num_points = 0;
    while (std::getline(file, line)) {
      if (line.rfind("#@ slope ", 0) == 0 && std::fabs(std::stod(line.substr(9)) / slope_ - 1.) > 1.e-6)
        throw CG_FATAL("SurvivalFactor:eikonal") << "Grid '" << path << "' was computed for B = " << line.substr(9)
                                                 << " GeV^-2, not " << slope_ << " GeV^-2: remove it to recompute.";
      if (const auto pos = line.find('#'); pos != std::string::npos)
        line.erase(pos);
      std::istringstream iss(line);
      std::vector<double> coord(5);
      double value;
      if (iss >> coord[0] >> coord[1] >> coord[2] >> coord[3] >> coord[4] >> value) {
        grid_.insert(coord, {value});
        ++num_points;
      }
    }
    if (num_points < 32)
      throw CG_FATAL("SurvivalFactor:eikonal") << "Not enough points in grid '" << path << "': " << num_points << ".";
    grid_.initialise();
    grid_limits_ = grid_.boundaries();
    CG_INFO("SurvivalFactor:eikonal") << "Survival factor grid (" << num_points << " points) loaded from '" << path
                                      << "'.";
  }

  void EikonalSurvivalFactor::writeGrid(const std::string& path) const {
    std::ofstream out(path);
    if (!out.is_open())
      throw CG_FATAL("SurvivalFactor:eikonal") << "Failed to open grid file '" << path << "'.";
    out << "# Eikonal survival factor; columns: pt(ob1) pt(ob2) acop(ob1,ob2) xi(ob1) xi(ob2) S^2\n"
        << "#@ slope " << std::setprecision(10) << slope_ << "\n";
    for (const auto& [coord, value] : grid_.values()) {
      for (const auto& c : coord)
        out << c << " ";
      out << value[0] << "\n";
    }
    CG_INFO("SurvivalFactor:eikonal") << "Survival factor grid written in '" << path << "'.";
  }

  void EikonalSurvivalFactor::computeGrid(const ParametersList& params) {
    const auto pt_range = params.get<Limits>("ptRange"), xi_range = params.get<Limits>("xiRange");
    const auto num_pt = params.get<int>("numPt"), num_acop = params.get<int>("numAcop"),
               num_xi = params.get<int>("numXi");
    if (num_pt < 2 || num_xi < 2 || num_acop < 2 || num_acop % 2 != 0)
      throw CG_FATAL("SurvivalFactor:eikonal")
          << "At least 2 nodes per variable are required, and an even number of acoplanarity nodes.";
    const auto pts = pt_range.generate(num_pt, true), xis = xi_range.generate(num_xi, true),
               acops = Limits{0., 1.}.generate(num_acop);
    std::vector<std::array<double, 5> > nodes;
    for (const auto& pt1 : pts)
      for (const auto& pt2 : pts)
        for (const auto& acop : acops)
          for (const auto& xi1 : xis)
            for (const auto& xi2 : xis)
              nodes.push_back({pt1, pt2, acop, xi1, xi2});
    const auto num_threads = std::max(1u, std::thread::hardware_concurrency());
    CG_INFO("SurvivalFactor:eikonal") << "Computing the survival factor on a grid of " << nodes.size()
                                      << " points, using " << num_threads << " thread(s).";
    std::vector<double> values(nodes.size());
    std::atomic<size_t> next{0};
    utils::ProgressBar progress(nodes.size(), 5);  // not thread-safe: only updated by the first worker
    progress.setTimer();
    std::vector<std::thread> workers;
    for (size_t i = 0; i < num_threads; ++i)
      workers.emplace_back([&, i] {
        for (size_t j; (j = next++) < nodes.size();) {
          values[j] = survivalFactor(nodes[j][0],
                                     nodes[j][1],
                                     M_PI * (1. - nodes[j][2]),
                                     nodes[j][3] * proton_mass_,
                                     nodes[j][4] * proton_mass_);
          if (i == 0)
            progress.update(next);
        }
      });
    for (auto& worker : workers)
      worker.join();
    for (size_t i = 0; i < nodes.size(); ++i)
      grid_.insert({nodes[i].begin(), nodes[i].end()}, {values[i]});
    grid_.initialise();
    grid_limits_ = grid_.boundaries();
  }
}  // namespace cepgen::survival
using cepgen::survival::EikonalSurvivalFactor;
REGISTER_SURVIVAL_FACTOR("eikonal", EikonalSurvivalFactor);
