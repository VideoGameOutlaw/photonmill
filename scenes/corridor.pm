# A colonnade in haze. One collimated quad plays the sun; everything else is scattering.
film width 1000 height 700 spp 384 depth 10 exposure 1.0 clamp 4 bloom 0.05
camera eye 0.55 1.75 6.2 look -0.1 1.95 -6 fov 46

medium haze scatter 0.068 0.069 0.073 absorb 0.004 0.004 0.004 g 0.55
fog haze
material stone diffuse color 0.60 0.54 0.46
material plaster diffuse color 0.66 0.60 0.52
material tile coated color 0.34 0.29 0.25 rough 0.3
material door diffuse color 0.22 0.09 0.05
material brass metal gold rough 0.2

quad at -2.2 0 -24 u 0 0 34 v 4.4 0 0 material tile
quad at -2.2 4.4 -24 u 4.4 0 0 v 0 0 34 material plaster
quad at 2.2 0 -24 u 0 0 34 v 0 4.4 0 material plaster
quad at -2.2 0 -24 u 4.4 0 0 v 0 4.4 0 material plaster
quad at -2.2 0 10 u 0 4.4 0 v 4.4 0 0 material plaster
# Left wall: plinth, lintel and the piers between openings.
box size 0.5 0.5 34 at -2.45 0.25 -7 material stone
box size 0.5 0.9 34 at -2.45 3.95 -7 material stone
box size 0.5 3.2 1.5 bevel 0.04 at -2.45 1.9 7.50 material stone
lathe material stone at -2.02 0.5 7.50 segments 64 profile 0.2 0 0.2 0 0.24 0.05 0.2 0.12 0.15 0.2 0.15 0.2 0.135 2.7 0.135 2.7 0.2 2.82 0.24 2.95 0.24 3.0
box size 0.5 3.2 1.5 bevel 0.04 at -2.45 1.9 4.30 material stone
lathe material stone at -2.02 0.5 4.30 segments 64 profile 0.2 0 0.2 0 0.24 0.05 0.2 0.12 0.15 0.2 0.15 0.2 0.135 2.7 0.135 2.7 0.2 2.82 0.24 2.95 0.24 3.0
box size 0.5 3.2 1.5 bevel 0.04 at -2.45 1.9 1.10 material stone
lathe material stone at -2.02 0.5 1.10 segments 64 profile 0.2 0 0.2 0 0.24 0.05 0.2 0.12 0.15 0.2 0.15 0.2 0.135 2.7 0.135 2.7 0.2 2.82 0.24 2.95 0.24 3.0
box size 0.5 3.2 1.5 bevel 0.04 at -2.45 1.9 -2.10 material stone
lathe material stone at -2.02 0.5 -2.10 segments 64 profile 0.2 0 0.2 0 0.24 0.05 0.2 0.12 0.15 0.2 0.15 0.2 0.135 2.7 0.135 2.7 0.2 2.82 0.24 2.95 0.24 3.0
box size 0.5 3.2 1.5 bevel 0.04 at -2.45 1.9 -5.30 material stone
lathe material stone at -2.02 0.5 -5.30 segments 64 profile 0.2 0 0.2 0 0.24 0.05 0.2 0.12 0.15 0.2 0.15 0.2 0.135 2.7 0.135 2.7 0.2 2.82 0.24 2.95 0.24 3.0
box size 0.5 3.2 1.5 bevel 0.04 at -2.45 1.9 -8.50 material stone
lathe material stone at -2.02 0.5 -8.50 segments 64 profile 0.2 0 0.2 0 0.24 0.05 0.2 0.12 0.15 0.2 0.15 0.2 0.135 2.7 0.135 2.7 0.2 2.82 0.24 2.95 0.24 3.0
box size 0.5 3.2 1.5 bevel 0.04 at -2.45 1.9 -11.70 material stone
lathe material stone at -2.02 0.5 -11.70 segments 64 profile 0.2 0 0.2 0 0.24 0.05 0.2 0.12 0.15 0.2 0.15 0.2 0.135 2.7 0.135 2.7 0.2 2.82 0.24 2.95 0.24 3.0
box size 0.5 3.2 1.5 bevel 0.04 at -2.45 1.9 -14.90 material stone
lathe material stone at -2.02 0.5 -14.90 segments 64 profile 0.2 0 0.2 0 0.24 0.05 0.2 0.12 0.15 0.2 0.15 0.2 0.135 2.7 0.135 2.7 0.2 2.82 0.24 2.95 0.24 3.0
box size 0.5 3.2 1.5 bevel 0.04 at -2.45 1.9 -18.10 material stone
lathe material stone at -2.02 0.5 -18.10 segments 64 profile 0.2 0 0.2 0 0.24 0.05 0.2 0.12 0.15 0.2 0.15 0.2 0.135 2.7 0.135 2.7 0.2 2.82 0.24 2.95 0.24 3.0
box size 0.5 3.2 1.5 bevel 0.04 at -2.45 1.9 -21.30 material stone
lathe material stone at -2.02 0.5 -21.30 segments 64 profile 0.2 0 0.2 0 0.24 0.05 0.2 0.12 0.15 0.2 0.15 0.2 0.135 2.7 0.135 2.7 0.2 2.82 0.24 2.95 0.24 3.0

# The sun: 0.35 degree half angle.
quad at -22.4363 6.0458 3.6179 u 22.4339 0.0000 -33.1167 v 2.3906 4.3246 1.6194 emit blackbody 4400 power 1500000 cone 0.35
# A faint skylight from the openings and a warm lamp by the far door.
quad at -6.5 0.5 8 u 0 0 -32 v 0 5 0 emit rgb 0.55 0.75 1.1 power 0.3
box size 1.5 2.7 0.2 at 0 1.35 -23.9 material door
sphere at 0.0 3.3 -23.2 radius 0.16 emit blackbody 2300 power 25
