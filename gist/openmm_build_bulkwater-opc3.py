from openmm.app import *
from openmm import *
from openmm import *
import openmm as mm
import openmm.app as app
import openmm.unit as unit
import parmed as pmd

# 1. create an empty topology with opc3 water
print('Creating bulk water box with OPC3 water molecules.')
forcefield = ForceField('amber19/opc3.xml')

modeller = Modeller(Topology(), [])
modeller.addSolvent(forcefield, model='tip3p', boxSize=Vec3(5.0, 5.0, 5.0) * unit.nanometers, neutralize=False, ionicStrength=0.0 * unit.molar)
print(f'Added {modeller.topology.getNumResidues()} OPC3 water molecules.')

# 2. create system for both the simulation and for export
system = forcefield.createSystem(modeller.topology, nonbondedMethod=PME, nonbondedCutoff=1.0 * unit.nanometers, constraints=HBonds)

system_for_export = forcefield.createSystem(modeller.topology, nonbondedMethod=PME, nonbondedCutoff=1.0 * unit.nanometers, constraints=None, rigidWater=False)

from openmm.app import PDBFile
PDBFile.writeFile(modeller.topology, modeller.positions, open('opc3_bulk.pdb', 'w'))
from openmm.app import PDBxFile
PDBxFile.writeFile(modeller.topology, modeller.positions, open('opc3_bulk.cif', 'w'))
structure = pmd.openmm.load_topology(modeller.topology, system_for_export, modeller.positions)
structure.save('opc3_bulk.prmtop', format='amber')
structure.save('opc3_bulk.inpcrd', format='rst7')
print('Exported prmtop, pdb, and cif.')

# 3. initialize integrator and platform, no need for gradual heating step
integrator = mm.LangevinMiddleIntegrator(300*unit.kelvin, 1.0/unit.picosecond, 0.002*unit.picoseconds)
seed=13
integrator.setRandomNumberSeed(seed)
print(f"Random seed: {seed}")
platform = mm.Platform.getPlatformByName('CUDA')
properties = {'CudaPrecision': 'mixed'}
simulation = app.Simulation(modeller.topology, system, integrator, platform, properties)
simulation.context.setPositions(modeller.positions)

# 4. energy minimization
print("Step 1: Energy minimization of water molecules...")
state_before = simulation.context.getState(getEnergy=True)
print(f"Potential energy before minimization: {state_before.getPotentialEnergy()}")
simulation.minimizeEnergy(maxIterations=10000)
state_after = simulation.context.getState(getEnergy=True)
print(f"Potential energy after minimization: {state_after.getPotentialEnergy()}")

# 5. equilibrate under NVT before initializing barostat
print("Step 2: NVT equilibration for 200 ps at 300 K...")
simulation.step(100000)

# 6. add barostat and equilibrate under NPT
print("Step 3: NPT equilibration for 500 ps at 300 K and 1 bar...")
system.addForce(mm.MonteCarloBarostat(1.0*unit.bar, 300*unit.kelvin))
simulation.context.reinitialize(preserveState=True)
simulation.step(250000)

# 7. production run for 10 ns, save every 2 ps like GIST runs (every 1000 steps given a step size of 2 fs)
# save to log every 5000 steps, so every 10 ps. record density as that is what is needed for cpptraj.
print("Step 4: Production run for 10 ns, saving every 2 ps.")
simulation.reporters.append(app.DCDReporter('opc3_bulk.dcd', 1000))
simulation.reporters.append(app.StateDataReporter(
    'opc3_bulk.log', 5000, step=True, potentialEnergy=True,
    temperature=True, density=True, progress=True, totalSteps=5000000, speed=True, remainingTime=True
))

simulation.step(5000000)
print('OPC3 water simulation complete.')
