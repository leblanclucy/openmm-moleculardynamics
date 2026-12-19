# for visualizing frontier orbitals after doing dft through orca
# gives slight transparency to make it easier to see the backbone even with the orbitals overlaid on top

cd /path/

# load highest occupied molecular orbital cube file
load homo2.cube, homo_map
isosurface homo_pos, homo_map, 0.03
color blue, homo_pos
isosurface homo_neg, homo_map, -0.03
color red, homo_neg
set transparency, 0.20, homo_pos
set transparency, 0.20, homo_neg

# adjust view before ray tracing and saving, make sure you save coordinates so you can compare LUMO
get_view
ray 2400, 2400
png glcnac2_homo.png, dpi=300

# i was comparing several compounds so this is optional if you aren't doing that
delete homo_pos
delete homo_neg
delete homo_map

# load lowest unoccupied molecular orbital cube file
load lumo2.cube, lumo_map
isosurface lumo_pos, lumo_map, 0.03
isosurface lumo_neg, lumo_map, -0.03
color blue, lumo_pos
color red, lumo_neg
set transparency, 0.20, lumo_pos
set transparency, 0.20, lumo_neg

ray 2400, 2400
png glcnac2_lumo.png, dpi=300
delete lumo_pos
delete lumo_neg
delete lumo_map
