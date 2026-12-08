import Config.Core as cepgen
import Config.ktProcess_cfi as kt
from Config.PDG_cfi import PDG
from Config.generator_cfi import generator

# Woods-Saxon nuclear form factors, shared by the kT-factorised photon fluxes and the optical Glauber survival factor
woods_saxon = cepgen.Module('WoodsSaxon')

process = kt.process.clone('pptoff',
    # optical Glauber non-overlap correction, exp(-sigma_NN^inel T_AB(b)), averaged over the photons kT
    survivalFactor = cepgen.Module('OpticalGlauber',
        formFactors = woods_saxon,
        #sigmaNN = 67.6,  # inelastic NN cross section (mb); default: sqrt(s_NN)-dependent parameterisation
        #dumpGrid = 'glauber_s2_grid.dat',
    ),
    processParameters = cepgen.Parameters(
        pair = PDG.muon,
    ),
    inKinematics = cepgen.Parameters(
        pz = (2510., 2510.),  # per nucleon (sqrt(s_NN) = 5.02 TeV)
        partonFluxes = (kt.HeavyIonFlux.PhotonElastic, kt.HeavyIonFlux.PhotonElastic),
        formFactors = woods_saxon,
        heavyIon1 = (208, 82),
        heavyIon2 = (208, 82),
    ),
    outKinematics = kt.process.outKinematics.clone(
        pt = (4.,),
        energy = (0.,),
        eta = (-2.4, 2.4),
        mx = (1.07, 1000.),
    ),
)

#--- events generation
generator.numEvents = 100000
