
load /Users/nloan/Downloads/salmonella/structural/data/complex_mut.pdb, cx
hide everything
bg_color white
show cartoon, polymer
color grey80, polymer
select lig, resn LIG
select ptr, resn PH2
select pocket, byres (polymer within 5 of lig)
show sticks, lig
show sticks, ptr
show sticks, pocket
color marine, lig
color yellow, ptr
util.cbag("pocket")
set cartoon_transparency, 0.5
orient lig
zoom lig, 8
set ray_opaque_background, 0
ray 1400, 1000
png /Users/nloan/Downloads/salmonella/structural/figures/pose_mut.png, dpi=150
save /Users/nloan/Downloads/salmonella/structural/figures/pose_mut.pse
