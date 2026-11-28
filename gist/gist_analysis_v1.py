import mdtraj as md
import numpy as np
from scipy.spatial import cKDTree

# change constants based on bulk water md run
V_VOXEL = 0.50 ** 3
RHO_0 = 0.0333
EWW_REF = -9.53

# load ligand coordinates from last frame of trajectory and topology file
with md.open("gist_seed13.dcd") as f:
    n = len(f)
t = md.load_frame("gist_seed13.dcd", n - 1, top="solvated_system.prmtop")
resnames = {"4YB", "0YB", "ROH"}
sel = np.array([a.index for a in t.topology.atoms if a.residue.name in resnames and a.element.symbol != "H"])
lig_xyz = t.xyz[0, sel] * 10.0

# filter gist.out data to rows within 5 angstroms of ligand heavy atoms
data = np.loadtxt("gist.out", skiprows=2)
mask = cKDTree(lig_xyz).query(data[:, 1:4])[0] <= 5.0
# extract columns of gist.out relevant to what i need to analyze
g_O, dTS_tr, dTS_or, Esw, Eww = data[mask][:, [5, 7, 9, 11, 13]].T

# sum number of water molecules, enthalpy, and solvent entropy
n_wat = (g_O * RHO_0).sum() * V_VOXEL
dE_sw = Esw.sum() * V_VOXEL
dE_ww = (Eww - EWW_REF * g_O * RHO_0).sum() * V_VOXEL
mTdS_tr = -dTS_tr.sum() * V_VOXEL
mTdS_or = -dTS_or.sum() * V_VOXEL
dG = dE_sw + dE_ww + mTdS_tr + mTdS_or

# export to csv
out_file = "gist_summary.csv"
header = "Voxels_Kept,Total_Voxels,N_wat,dE_sw,dE_ww,minus_TdS_trans,minus_TdS_orient,dG_solv"
row = np.array([[mask.sum(), len(data), n_wat, dE_sw, dE_ww, mTdS_tr, mTdS_or, dG]])
np.savetxt(out_file, row, delimiter=",", header=header, comments="", fmt=["%d", "%d"] + ["%.4f"] * 6)