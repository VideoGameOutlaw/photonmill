# A Cornell-style room with interference films: a soap bubble, an oxide-coated metal ball,
# a solid glass ball and a step-cut glass block.
film width 1000 height 700 spp 512 depth 16 exposure 1.15 photons 60 clamp 12 bloom 0.03
camera eye 0 2.15 8.3 look 0 2.02 0 fov 38

material white diffuse color 0.76 0.75 0.72
material teal diffuse color 0.06 0.34 0.40
material coral diffuse color 0.68 0.17 0.10
material floor coated color 0.62 0.60 0.56 rough 0.22
material soap bubble thickness 310 ior 1.34
material oxide metal 2.3 3.1 rough 0.07 film 128 2.4
material glass dielectric bk7
material heated metal copper rough 0.28

quad at -3.4 0 -3 u 0 0 9 v 6.8 0 0 material floor
quad at -3.4 4.4 -3 u 6.8 0 0 v 0 0 6 material white
quad at -3.4 0 -3 u 6.8 0 0 v 0 4.4 0 material white
quad at -3.4 0 -3 u 0 4.4 0 v 0 0 6 material teal
quad at 3.4 0 -3 u 0 0 6 v 0 4.4 0 material coral
quad at -1.1 4.38 -1.1 u 2.2 0 0 v 0 0 1.8 emit blackbody 5600 power 13

box size 1.9 1.3 1.9 rotate 0 24 0 at -1.55 0.65 -1.1 material white
sphere at -1.55 2.27 -1.1 radius 0.97 material oxide
sphere at 1.5 1.75 -0.6 radius 1.25 material soap
sphere at 0.15 0.62 1.35 radius 0.62 material glass
sphere at -1.5 0.36 1.75 radius 0.36 material heated
sphere at 2.3 0.42 1.5 radius 0.42 material soap
