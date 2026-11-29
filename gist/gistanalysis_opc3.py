# calculates the reference water-water interaction energy for bulk water (Eww)
import numpy as np

# this is bulk water density. needed to run a bulk water simulation first for just 10 ns
# obtained this value by taking the density values from the openmm log, averaging across last 5 ns
# then multiplying by Avogadro's number, and dividing by molar mass of H2O and 10^24
RHO_0 = 0.03327

with open('gistopc3.out') as f:
    f.readline()
    cols = f.readline().split()

# double check column names in gist.out or else this won't match and nothing will be calculated
bulk = np.loadtxt('gistopc3.out', skiprows=2)
g_O = bulk[:, cols.index('g_O')]
Eww = bulk[:, cols.index('Eww-dens(kcal/mol/A^3)')]
dTS_tr = bulk[:, cols.index('dTStrans-dens(kcal/mol/A^3)')]
dTS_or = bulk[:, cols.index('dTSorient-dens(kcal/mol/A^3)')]

# should get a number around -10 to -11, then 1, then ~0, then ~0
# if not double check the correct columns were chosen
# Eww is the important one but the other 3 are more just quality checks
EWW_REF = Eww.sum()/(g_O*RHO_0).sum()
print(f'EWW_REF = {EWW_REF:.4f} kcal mol-1')
print(f'mean g_O = {g_O.mean():.4f}')
print(f'mean dTStrans = {dTS_tr.mean():.4f}')
print(f'mean dTS_or = {dTS_or.mean():.4f}')