from collections import OrderedDict
from shapely.geometry import box
from femwell.mesh import mesh_from_OrderedDict
from femwell.maxwell.waveguide import compute_modes
from skfem import Basis, ElementTriP0
from skfem.io.meshio import from_meshio
import numpy as np, time
t=time.time()
polygons = OrderedDict(core=box(-0.25,0,0.25,0.22), box=box(-2,-2,2,0), clad=box(-2,0,2,2))
res = dict(core={"resolution":0.02,"distance":0.5})
mesh = from_meshio(mesh_from_OrderedDict(polygons, res, default_resolution_max=0.2))
b0 = Basis(mesh, ElementTriP0()); eps = b0.zeros()
for s,n in {"core":3.476,"box":1.444,"clad":1.444}.items(): eps[b0.get_dofs(elements=s)] = n**2
modes = compute_modes(b0, eps, wavelength=1.55, num_modes=2, order=1)
print([m.n_eff for m in modes], [m.te_fraction for m in modes], time.time()-t)
