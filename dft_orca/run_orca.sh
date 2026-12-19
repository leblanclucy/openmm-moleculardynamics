#!/bin/bash

# this runs orca calculations using parallel processing for my ligands of interest
# just including this here for later reference in case it needs to be redone
~/orca_6_1_1_linux_x86-64_shared_openmpi418_nodmrg/orca wb97mv-gas-glcnac2.in > wb97mv-gas-glcnac2.out && ~/orca_6_1_1_linux_x86-64_shared_openmpi418_nodmrg/orca wb97mv-gas-glcnac3.in > wb97mv-gas-glcnac3.out && ~/orca_6_1_1_linux_x86-64_shared_openmpi418_nodmrg/orca wb97mv-gas-glcnac4.in > wb97mv-gas-glcnac4.out && ~/orca_6_1_1_linux_x86-64_shared_openmpi418_nodmrg/orca wb97mv-gas-glcnac5.in > wb97mv-gas-glcnac5.out && ~/orca_6_1_1_linux_x86-64_shared_openmpi418_nodmrg/orca wb97mv-gas-glcnac6.in > wb97mv-gas-glcnac6.out
