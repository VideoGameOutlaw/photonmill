# Metals and glass on a lacquered table, shot wide open through a six-blade iris.
film width 1000 height 700 spp 512 depth 12 exposure 1.0 photons 40 clamp 12 bloom 0.06
camera eye 0.2 2.35 9.0 look 0.15 1.35 0 fov 27 aperture 0.17 focus 9.0 blades 6 rotate 15

material lacquer coated color 0.10 0.045 0.03 rough 0.18
material wall diffuse color 0.08 0.20 0.24
material gold metal gold rough 0.24
material goldpolish metal gold rough 0.08
material copper metal copper rough 0.3
material steel metal aluminium rough 0.12
material blued metal 2.3 3.1 rough 0.14 film 30 2.4
material glass dielectric sf10
material pearl coated color 0.80 0.78 0.74 rough 0.12

quad at -14 0 -14 u 0 0 24 v 28 0 0 material lacquer
quad at -30 -2 -14 u 60 0 0 v 0 24 0 material wall

# A tall gold vase.
lathe material gold at -1.45 0 -0.45 segments 160 subdivide 12
+ profile 0 0  0 0  0.46 0  0.46 0  0.50 0.05  0.40 0.14  0.56 0.5  0.72 1.0  0.62 1.5  0.34 1.92  0.22 2.25  0.26 2.5  0.42 2.68  0.42 2.68  0.37 2.67  0.21 2.48  0.16 2.2  0.16 2.2 0 2.1
# A copper bowl holding two pearls.
lathe material copper at 0.45 0 0.35 segments 160 subdivide 12
+ profile 0 0  0 0  0.36 0  0.36 0  0.38 0.06  0.5 0.13  0.78 0.36  0.92 0.72  0.92 0.72  0.87 0.72  0.72 0.4  0.4 0.19  0 0.15
sphere at 0.30 0.53 0.22 radius 0.36 material pearl
sphere at 0.78 0.60 0.50 radius 0.24 material goldpolish
# A polished sphere, a heat-blued ring and a lens in a gold rim.
sphere at 1.95 0.62 -0.75 radius 0.62 material steel
torus at -0.45 0.12 1.35 radius 0.42 tube 0.12 material blued
lens at 1.95 0.62 1.0 axis -0.28 0.1 1 curvature 1.15 1.15 aperture 0.52 material glass
torus at 1.95 0.62 1.0 axis -0.28 0.1 1 radius 0.56 tube 0.065 material goldpolish

# Softboxes.
quad at -5.6 0.9 0.2 u 0 4.4 0 v 1.2 0 4.6 emit blackbody 4000 power 3.4
quad at 5.2 2.2 -3.5 u 0 0 5 v -1.2 2.6 0 emit blackbody 5200 power 2.4
quad at -3 6.5 -2.5 u 6 0 0 v 0 0 2.4 emit blackbody 4500 power 1.3
env zenith 0.11 0.12 0.14 horizon 0.20 0.18 0.17 ground 0.05 0.04 0.04
# Distant lamps turn into hexagons.
sphere at -5.2 3.4 -12 radius 0.12 emit blackbody 2300 power 30
sphere at -3.9 4.5 -12.5 radius 0.12 emit blackbody 2900 power 30
sphere at -2.4 3.7 -11.5 radius 0.12 emit blackbody 2000 power 30
sphere at -0.9 4.7 -12 radius 0.12 emit blackbody 2600 power 30
sphere at 0.6 3.8 -12.5 radius 0.12 emit blackbody 3400 power 30
sphere at 1.9 4.6 -11.5 radius 0.12 emit blackbody 2200 power 30
sphere at 3.2 3.5 -12 radius 0.12 emit blackbody 2700 power 30
sphere at 4.6 4.3 -12.5 radius 0.12 emit blackbody 2100 power 30
sphere at 5.8 3.2 -12 radius 0.12 emit blackbody 3000 power 30
sphere at -4.6 2.1 -12 radius 0.12 emit blackbody 2500 power 30
sphere at 4.0 2.0 -12 radius 0.12 emit blackbody 2300 power 30
