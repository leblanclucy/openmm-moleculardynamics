# for visualizing electrostatic potential maps after running orca
# can show electrophilic sites: https://www.faccts.de/docs/orca/6.1/tutorials/prop/esp.html for reference

cd /<path>/
load eldens2.cube, dens
load wb97mv-smd-glcnac2.scfp.esp.cube, esp
isosurface surf, dens, 0.001
ramp_new espramp, esp, [-0.1, 0, 0.1], [red, white, blue]
set surface_color, espramp, surf
set transparency, 0.3, surf
get_view
ray 2400, 2400
png glcnac2_esp.png, dpi=300
delete esp
delete dens
delete surf
