# determines the dimensions of the simulation box for a bulk water run
# need to do this before cpptraj GIST so that constants, mainly Eww, can be updated in the gist_analysis.py file
import mdtraj as md

t = md.load('opc3_bulk.dcd', top='opc3_bulk.prmtop')
box_A = t.unitcell_lengths.mean(axis=0) * 10
print('Mean box (A):', box_A.round(2))
print('grid center:    ', (box_A/2.0).round(2))