import meep as mp, numpy as np, p3_mmi_meep as P
W=8.0; ys=[-3*W/8,-W/8,W/8,3*W/8]
geo,cell,lio,yi,yo=P.geometry_mmi(4,4,W,120.25,ys,ys)
print(cell, yi, yo)
sim=mp.Simulation(cell_size=cell,geometry=geo,resolution=8,boundary_layers=[mp.PML(1)],default_material=mp.Medium(index=1.444))
sim.init_sim()
L=120.25; xin=-L/2-lio+3
for y in yi: print('eps at input mon', y, sim.get_epsilon_point(mp.Vector3(xin,y)))
print('eps mmi center', sim.get_epsilon_point(mp.Vector3(0,0)))
