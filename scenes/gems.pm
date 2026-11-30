# Cut stones on slate: a round brilliant diamond, a ruby-tinted brilliant, a step-cut emerald
# and a pale blue brilliant. A small key light makes the caustics crisp enough to disperse.
film width 1000 height 700 spp 512 depth 24 exposure 1.05 photons 90 clamp 10 bloom 0.07
camera eye 0.3 4.6 7.2 look 0.1 0.35 0.15 fov 31 aperture 0.05 focus 8.0 blades 7

medium ruby absorb 0.06 1.5 1.1
medium emerald absorb 1.4 0.08 0.9
medium ice absorb 0.42 0.13 0.02
material slate coated color 0.055 0.065 0.09 rough 0.55
material diamond dielectric diamond
material ruby dielectric sapphire medium ruby
material emerald dielectric bk7 medium emerald
material ice dielectric diamond medium ice

quad at -20 0 -20 u 0 0 40 v 40 0 0 material slate
brilliant scale 1.15 rotate 0 0 -40.8 at -0.2 0.775 0.2 material diamond
brilliant scale 0.72 rotate 40.8 0 20 at 2.15 0.5 0.9 material ruby
stepcut scale 0.9 rotate 0 28 0 at -2.5 0.855 -1.0 material emerald
brilliant scale 0.55 rotate 0 20 40.8 at 1.4 0.37 -1.9 material ice
brilliant scale 0.34 rotate -20 20 40.8 at -1.75 0.24 1.65 material diamond
brilliant scale 0.22 rotate 40.8 0 0 at 0.95 0.15 2.2 material diamond

# Two small keys, one overhead softbox and tall strips that the facets can flash.
sphere at 4.5 7.0 -4.0 radius 0.26 emit blackbody 6000 power 2600
sphere at -5.0 5.5 -2.5 radius 0.26 emit blackbody 4000 power 300
quad at -2 6.5 0.2 u 4 0 0 v 0 0 1.2 emit d65 power 1.2
quad at 6 1.0 4.2 u 0 3.6 0 v -0.5 0 0.5 emit blackbody 7500 power 18
quad at -6 1.0 3.2 u 0 3.6 0 v 0.5 0 0.5 emit blackbody 5200 power 18
quad at -4.5 2.5 -6 u 0.5 0 0.3 v 0 3.2 0 emit blackbody 8000 power 20
quad at 1.0 5.6 5.6 u 1.4 0 0 v 0 0.3 0.4 emit d65 power 18
env zenith 0.03 0.04 0.07 horizon 0.10 0.11 0.15 ground 0.02 0.02 0.02
