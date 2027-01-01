import numpy as np

from impactx import ImpactX, distribution, elements

sim = ImpactX()

sim.space_charge = False
sim.slice_step_diagnostics = True

sim.init_grids()

# Initialize particle beam
kin_energy_MeV = 250.0
bunch_charge_C = 1.0e-9
npart = 1000

# Reference particle
ref = sim.beam.ref
ref.set_species("proton").set_kin_energy_MeV(kin_energy_MeV)

distr = distribution.Waterbag(
    lambdaX=1.0e-3,
    lambdaY=1.0e-3,
    lambdaT=1.0e-3,
    lambdaPx=1.0e-4,
    lambdaPy=1.0e-4,
    lambdaPt=1.0e-4,
)
sim.add_particles(bunch_charge_C, distr, npart)

sim.lattice.append(
    elements.AppliedField(
        name="dipole",
        ds=0.1,
        unit=1,
        xmin=-0.1,
        xmax=0.1,
        ymin=-0.1,
        ymax=0.1,
        bx=np.full((4, 4, 4), 1.0e-3),
    )
)

# Simulate
sim.track_particles()

# Clean Shutdown
sim.finalize()
