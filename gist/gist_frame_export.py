# purpose: use mdtraj to export the final frame of an MD simulation for visualization
# also removes solvent because i plan to visualize against cpptraj GIST .dx files

import mdtraj as md

with md.open('gist_os_seed13.dcd') as f:
    n = len(f)
# zero indexed so it's n-1
t = md.load_frame('gist_os_seed13.dcd', n-1, top='solvated_system.prmtop')
t = t.atom_slice(t.topology.select('not resname HOH and not resname NA and not resname CL'))
t.save_pdb('last_frame.pdb')
print(f'Exported MD frame {n} for visualization.')
