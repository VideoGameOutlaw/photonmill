# Newton's experiment on a table top. A collimated sheet of D65 light grazes the table,
# crosses a 60 degree SF11 prism near minimum deviation and fans into a spectrum.
film width 1000 height 700 spp 256 depth 14 exposure 1.1 photons 70 bloom 0.05 clamp 3
camera eye 0.6 6.6 7.4 look 0.45 0.0 0.1 fov 40

material table diffuse color 0.66 0.64 0.62
material glass dielectric sf11

quad at -30 0 -30 u 0 0 60 v 60 0 0 material table
prism side 2.2 height 1.5 bevel 0.035 rotate 0 -13.10 0 at -1.0 0 -1.5 material glass

quad at -9.9483 0.3800 1.0691 u 0.1710 1.8200 -0.0622 v 0.0547 0.0000 0.1504 emit d65 power 4200000 cone 0.12

# A high softbox behind the prism glints on its bevels; the sky lifts the table out of black.
quad at -6 5 -9 u 12 0 0 v 0 3.5 2.5 emit rgb 0.75 0.9 1.2 power 0.5
env zenith 0.022 0.03 0.05 horizon 0.16 0.2 0.3 ground 0.02 0.02 0.02
