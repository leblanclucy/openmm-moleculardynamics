# first, run cpptraj GIST on a restrained trajectory to measure solvent enthalpy and entropy (openmmbuild_gist-holo.py)
# export the final frame of the trajectory for visualization against the dx files (gist_frame_export.py)
# this shows you how to visualize in pymol

cd /path/

load last_frame.pdb

# take ligand out as a separate object
extract ligand, resn 4YB or resn 0YB or resn ROH
hide spheres, ligand
show sticks, ligand
util.cba(11,"ligand",_self=cmd)
cmd.color_deep("purple", 'last_frame', 0)

# load dx files: gO is the central oxygen atom density
# Esw indicates the energy between the solvent and solute
# dTSsix is the six dimensional entropy penalty of the solvent
load gist-gO.dx, gO
load gist-Esw-dens.dx, Esw
load gist-dTSsix-dens.dx, dTS

# sets up initial mesh to show water molecule distribution
# play around with the second number to determine size of mesh
isomesh gO_mesh4, gO, 4.0
set mesh_width, 0.45
set mesh_quality, 2

# color mesh by esw enthalpy
# blue = favorable, red = unfavorable
ramp_new esw_ramp, Esw, [-2, 0, 2], [blue, white, red]
color esw_ramp, gO_mesh4

#ray trace and save
ray 2600, 1800
png gist-Esw.png

# hide everything save color bar/key separately
ray 1000, 1000
png ramp-Esw.png

# color mesh by entropy
# in tables, entropy is presented as -dTS, meaning it would be reported as the opposite sign that it is in the .dx file
# thus the ramp has colors in the opposite direction as enthalpy
ramp_new dts_ramp, dTS, [-1.5, 0, 0.5], [red, white, blue]
color dts_ramp, gO_mesh4
rebuild

#ray trace and save
ray 2600, 1800
png gist-dTS.png

# save color bar/key as well
ray 1000, 1000
png ramp-dTS.png
