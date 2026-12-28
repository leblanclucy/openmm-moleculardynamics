# exports dry complex and trajectory, adapted for apo form

import os
import subprocess
import parmed as pmd
from parmed.tools.changeradii import mbondi2

# 1. load the original complex topology (.prmptop file, created during MD run) and coordinates
complex_top = pmd.load_file('solvated_system.prmtop')

# set intrinsic radii to mbondi2. this prevents a crash later with MMPBSA.py.
print("Changing intrinsic radii to mbondi2...")
mbondi2(complex_top)

# define target selection strings so that you can remove the solvent from the system, isolating just the enzyme.
water_ions = ':HOH,WAT,NA,CL'

# 2. extract the enzyme ONLY, excluding the substrate, water, or ions.
enzyme_top = complex_top[:]
enzyme_top.strip(f'{water_ions}')
enzyme_top.box = None  # Clear periodic boundary box info
enzyme_top.save('enzyme.prmtop', overwrite=True)
print("Enzyme extracted from topology.")

# 3. use cpptraj to remove the solvent from the trajectory file, which was centered using unwrap.py.
print("Removing water and ions from trajectory...")
cpptraj_input = 'cpptraj_strip.in'
cpptraj_instructions = f"""parm solvated_system.prmtop
trajin trajectory_centered.dcd
strip {water_ions}
trajout trajectory_no-solvent.nc netcdf
run
quit
"""

with open(cpptraj_input, 'w') as f:
    f.write(cpptraj_instructions)

subprocess.run(['cpptraj', '-i', cpptraj_input], stdout=subprocess.DEVNULL)

if os.path.exists(cpptraj_input):
    os.remove(cpptraj_input)
print("Trajectory cleaned successfully (saved as trajectory_no-solvent.nc).")
