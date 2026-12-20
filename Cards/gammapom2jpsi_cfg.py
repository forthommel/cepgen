import Config.Core as cepgen
import Config.ktProcess_cfi as kt
from Config.PDG_cfi import PDG

# Exclusive J/psi in photon-pomeron fusion, pomeron from the Donnachie-Landshoff flux (PR #136).
# Pomeron parameters below are tuned to the H1 parametrisation of sigma(gamma p -> J/psi p).
# Swap partonFluxes for the mirrored configuration: in pp both contribute (interference not included).
pomeron = cepgen.Module('PomeronElastic', epsilon = 0.1917, alphaPrime = 0.1287)

process = kt.process.clone('gammapom2vm',
    processParameters = cepgen.Parameters(
        mode = cepgen.ProcessMode.ElasticElastic,
        meson = 443,
        # leptonicWidth: B(ee) x Gamma_tot taken from the built-in PDG table if not set (in GeV)
        quarkCouplingRatio = 0.2590,  # beta_c / beta_0
    ),
    inKinematics = cepgen.Parameters(
        pdgIds = (PDG.proton, PDG.proton),
        pz = (6500., 6500.),
        partonFluxes = (kt.ProtonFlux.PhotonElasticBudnev, pomeron),
    ),
    outKinematics = cepgen.Parameters(
        qt = (0., 3.),
        rapidity = (-5., 5.),
    ),
)
integrator = cepgen.Module('Vegas', numFunctionCalls = 200000, iterations = 5)
